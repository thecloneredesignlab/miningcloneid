"""Run and verify a single frozen V6 paired refit on one RED array task."""

import fcntl
import os
from contextlib import contextmanager
from pathlib import Path
from shutil import copytree
from tempfile import TemporaryDirectory

import calibrate_bootstrap as batch
from bootstrap_pilot import bound_observations
from recover_bootstrap_pairs import Case, review_arm
from scan import ARCHIVES, cpu, digest, independent_score, read, write


def pair_dir(anchor, parameter, index):
    return anchor / "pairs" / parameter / f"replicate_{index:03d}"


@contextmanager
def locked(path, flags=fcntl.LOCK_EX):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a") as stream:
        fcntl.flock(stream, flags)
        yield


class ArrayRefits(batch.PairedRefits):
    """Continue an interrupted dispatch using its already chosen start."""

    def __init__(self, anchor, parameter):
        super().__init__(anchor, float("inf"), parameter)

    def dispatch(self, case, arm, kind, step):
        attempt = f"{case.seed}_{arm[0]}_{kind}_{step + 1}"
        saved = next((r for r in read(self.out / "dispatches.tsv") if r["attempt"] == attempt), None)
        if saved is None:
            return super().dispatch(case, arm, kind, step)
        existing = next((r for r in self.rows[case.seed, arm] if r["attempt"] == attempt), None)
        if existing and existing["solver_message"] != "CPU allocation exhausted during optimization":
            return
        if existing:
            files = ("refit_endpoints.tsv", "direction_checks.tsv", "refit_budget_ledger.tsv")
            self.rows[case.seed, arm].remove(existing)
            self.new = [r for r in self.new if r["attempt"] != attempt]
            for filename in files:
                path = self.out / filename
                if path.exists():
                    # Only edit the continuation copy. Preserve the original interrupted record.
                    preserved = self.out / f"interrupted_{filename}"
                    if not preserved.exists():
                        preserved.write_bytes(path.read_bytes())
                    retained = [r for r in read(path) if r.get("attempt") != attempt]
                    if retained:
                        write(path, retained)
                    else:
                        path.unlink()
        self.current_start = (saved["source"], self.run.start(saved))
        try:
            self.optimize(case, arm, kind, step)
        finally:
            self.current_start = None


def audit_archived(anchor, parameter, index):
    """Replay archived endpoints and the paired likelihood without optimizing."""
    original = pair_dir(anchor, parameter, index)
    receipt, = read(original / "pair.tsv")
    batch.pair_receipt(anchor, receipt)
    slot = next(r for r in read(anchor / "seed_manifest.tsv") if int(r["replicate"]) == index)
    with TemporaryDirectory(prefix="v6-pair-replay-") as tmp:
        dest = Path(tmp) / "pair"
        copytree(original, dest)
        fit = ArrayRefits(anchor, parameter)
        fit.out = dest
        arrays, generated, checksum = batch.dataset(fit.model, fit.anchor, slot, dest)
        assert generated is None and checksum == receipt["observations_sha256"]
        case = Case(dict(slot, value=fit.value), arrays, dest)
        with bound_observations(fit.model, arrays):
            for entry in read(dest / "refit_endpoints.tsv"):
                vector = fit.conf.vector(entry)
                independent_score(fit.model, fit.conf.unmap(vector)[0], entry)
                fit.rows[case.seed, entry["arm"]].append(entry)
            replay = fit.audit_pair(case)
            for arm in ("restricted", "unrestricted"):
                fixed = fit.conf.constraints(*case.fit_target(arm))
                _, qualified = review_arm(fit.run, fit.rows[case.seed, arm], fixed)
                assert len(qualified) == int(receipt[arm + "_qualified_starts"])
        assert replay["status"] == receipt["status"]
        if receipt["status"] == "verified":
            assert abs(replay["statistic"] - float(receipt["statistic"])) < 2e-7
        return dict(parameter=parameter, replicate=index, archived_status=receipt["status"],
                    observations_sha256=checksum, replay_status=replay["status"],
                    archived_statistic=receipt["statistic"], replay_statistic=replay["statistic"])


def set_admission(anchor, task, state=""):
    ledger = anchor / "admission.tsv"
    index = int(task["replicate"])
    with locked(anchor / ".admission.lock"):
        rows = {int(r["replicate"]): r for r in read(ledger)}
        prior = {int(r["replicate"]) for r in read(anchor / "prior_pairs.tsv") if r["status"] == "unresolved"}
        if not state:
            failures = (prior - {i for i, r in rows.items() if r["state"] == "verified"}) | {
                i for i, r in rows.items() if r["state"] in ("unresolved", "technical_failure")
            }
            state = "stopped_before_fit" if len(failures) >= batch.FAIL_STOP else "admitted"
            rows[index] = dict(replicate=index, seed=task["seed"],
                               array_job=os.getenv("SLURM_ARRAY_JOB_ID", ""),
                               array_task=os.getenv("SLURM_ARRAY_TASK_ID", ""),
                               failures_at_admission=len(failures), state=state)
        else:
            assert rows[index]["state"] == "admitted"
            rows[index]["state"] = state
        write(ledger, [rows[i] for i in sorted(rows)])
        return state


def execute(round_dir, task, manifest_anchor):
    started = cpu()
    anchor = round_dir / "anchors" / task["anchor"]
    batch.check_seal(anchor / "FREEZE.sha256")
    assert digest(anchor / "FREEZE.sha256") == manifest_anchor["input_sha256"]
    index = int(task["replicate"])
    seeds = read(anchor / "seed_manifest.tsv")
    assert len(seeds) == batch.B and seeds[index - 1]["seed"] == task["seed"]
    seed = seeds[index - 1]
    assert (int(seed["replicate"]), seed["parameter"]) == (index, manifest_anchor["parameter"])
    destination = pair_dir(anchor, seed["parameter"], index)
    with locked(anchor / "locks" / f"{index:03d}.lock", fcntl.LOCK_EX | fcntl.LOCK_NB):
        if (destination / "execution.tsv").exists():
            previous, = read(destination / "execution.tsv")
            assert previous["seed"] == seed["seed"]
            if previous["status"] in ("verified", "unresolved"):
                result, = read(destination / "pair.tsv")
                batch.pair_receipt(anchor, result)
                for entry in read(anchor / "admission.tsv"):
                    if int(entry["replicate"]) == index and entry["state"] == "admitted":
                        set_admission(anchor, task, result["status"])
            return
        if set_admission(anchor, task) != "admitted":
            print(f"Frozen replicate {index} skipped after the unresolved-pair stop.", flush=True)
            return
        original = task["previous_sample"]
        if original and not destination.exists():
            destination.parent.mkdir(exist_ok=True, parents=True)
            copytree(ARCHIVES / original, destination)
        else:
            destination.mkdir(exist_ok=True, parents=True)
        # A copied receipt remains evidence of the previous run until this task finishes.
        try:
            previous_hash = digest(destination / "observations.tsv") if original else ""
            if original:
                assert previous_hash == task["observations_file_sha256"]
            fit = ArrayRefits(anchor, seed["parameter"])
            fit.pair(seed, destination)
            result, = read(destination / "pair.tsv")
            batch.pair_receipt(anchor, result)
            if original:
                assert digest(destination / "observations.tsv") == previous_hash
            write(destination / "execution.tsv", [dict(
                seed=seed["seed"], status=result["status"], new_cpu_seconds=cpu() - started,
                recovered_frozen_observations=bool(original), mode=task["mode"],
            )])
            set_admission(anchor, task, result["status"])
        except Exception:
            set_admission(anchor, task, "technical_failure")
            raise

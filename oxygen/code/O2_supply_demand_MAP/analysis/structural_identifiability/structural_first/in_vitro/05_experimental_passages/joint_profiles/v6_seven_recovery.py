"""Recover selected V6 refits on their archived bootstrap draws."""

import argparse
import os
from pathlib import Path
from shutil import copytree
from tempfile import TemporaryDirectory

import numpy as np

import calibrate_bootstrap as batch
from bootstrap_pilot import bound_observations
from recover_bootstrap_pairs import Case, active_distance, feasible_rows
from scan import (ARCHIVES, MATERIAL_SEPARATION, apply_fixed, cpu, digest,
                  exact_margins, independent_score, read, write)
from v6_pair_array import ArrayRefits, locked, pair_dir
from v6_target_recovery import accounting


OUT = ARCHIVES / "20261205_v6_seven_confirmation_01"
RECOVERY = OUT / "recovery"
LATEST = "20261204_v6_remaining_confirmation_01"
PRECISION = "20261204_v6_precision_followup_01"
SPECS = {
    1: {
        "a81_p_mis_base_lower": (LATEST, (8,), 3),
        "a41_mu_hp_upper": (LATEST, (4,), 8),
    },
    2: {
        "a61_k_o_mis_upper": (LATEST, (6,), 13),
        "a13_p_wgd_upper": (LATEST, (1,), 7),
        "a11_n_O_lower": (LATEST, (1,), 23),
        "a12_buffer_smax_upper": (LATEST, (1,), 16),
        "a18_gamma_mu_upper": (PRECISION, (2, 3), 14),
    },
}
HARD = {545: (0, 1), 789: (0, 1), 1488: (2, 2)}
FROZEN_PAIR_FILES = ("pair.tsv", "observations.tsv", "observations_receipt.tsv",
                     "dispatches.tsv", "refit_endpoints.tsv", "direction_checks.tsv",
                     "refit_budget_ledger.tsv", "nesting_receipts.tsv")
LEDGERS = ("dispatches.tsv", "refit_endpoints.tsv", "direction_checks.tsv", "refit_budget_ledger.tsv")


def stage_dir(stage):
    assert stage in SPECS
    return RECOVERY / f"stage_{stage:02d}"


def source_rows(stage, targets=None):
    """Select every fresh unresolved pair in the specified archival looks."""
    specs = SPECS[stage]
    selected = tuple(specs if targets is None else targets)
    assert selected and len(set(selected)) == len(selected) and set(selected) <= specs.keys()
    assert stage == 2 or set(selected) == specs.keys()
    for label in (name for name in specs if name in selected):
        source_archive, looks, count = specs[label]
        archive = ARCHIVES / source_archive
        sealed = dict((name, sha) for sha, name in batch.seal(archive / "FINAL.sha256"))
        stat, = [r for r in read(archive / "precision_audit.tsv") if r["anchor"] == label]
        assert digest(archive / "precision_audit.tsv") == sealed["precision_audit.tsv"]
        a = archive / "anchors" / label
        assert digest(a / "FREEZE.sha256") == stat["input_sha256"]
        assert sealed[f"anchors/{label}/FREEZE.sha256"] == stat["input_sha256"]
        batch.check_seal(a / "FREEZE.sha256")
        packet = ARCHIVES / stat["packet"]
        assert digest(packet / "FREEZE.sha256") == stat["source_sha256"]
        packet_entries = {name: sha for sha, name in batch.seal(packet / "FREEZE.sha256")}
        # The pair must use the same generator and two start sources as the original packet.
        for name in ("anchors.tsv", "baseline_vector.tsv", "generator_vectors.tsv", "observed_receipt.tsv"):
            assert digest(a / name) == packet_entries[name]
            if (packet / name).is_file():
                assert digest(packet / name) == packet_entries[name]
        seeds = {int(r["replicate"]): r for r in read(a / "seed_manifest.tsv")}
        assert len(seeds) == len({r["seed"] for r in seeds.values()}) >= 1599
        dispositions = {}
        for look in looks:
            name = f"stages/stage_{look:02d}/pair_dispositions.tsv"
            path = archive / name
            if name in sealed:
                assert digest(path) == sealed[name]
            else:
                seal = path.parent / "COLLECT.sha256"
                assert digest(seal) == sealed[str(seal.relative_to(archive))]
                check = {filename: sha for sha, filename in batch.seal(seal)}
                assert digest(path) == check[path.name]
            for row in read(path):
                if row["anchor"] != label:
                    continue
                index = int(row["replicate"])
                assert index not in dispositions and row["seed"] == seeds[index]["seed"]
                assert row["result"] in ("verified", "unresolved")
                dispositions[index] = row
        assert set(dispositions) == set(range(200, 1600))
        selected_pairs = [j for j, r in sorted(dispositions.items()) if r["result"] == "unresolved"]
        assert len(selected_pairs) == count == int(stat["fresh_unresolved"])
        if label == "a81_p_mis_base_lower":
            assert set(selected_pairs) == HARD.keys()
        for j in selected_pairs:
            r_count, u_count = HARD[j] if label == "a81_p_mis_base_lower" else (1, 1)
            yield dict(source_archive=source_archive, source_anchor=label, parameter=stat["parameter"],
                       value=stat["value"], coordinate=stat["coordinate"], replicate=j,
                       seed=seeds[j]["seed"], block="Fresh", restricted_requested=r_count,
                       unrestricted_requested=u_count, anchor_seal_sha256=stat["input_sha256"])


def source_paths(task):
    anchor = ARCHIVES / task["source_archive"] / "anchors" / task["source_anchor"]
    source = pair_dir(anchor, task["parameter"], int(task["replicate"]))
    return anchor, source


def source_receipt(task, anchor, source):
    assert digest(anchor / "FREEZE.sha256") == task["anchor_seal_sha256"]
    row, = read(source / "pair.tsv")
    assert (row["parameter"], row["seed"], int(row["replicate"]), row["status"]) == (
        task["parameter"], task["seed"], int(task["replicate"]), "unresolved")
    batch.pair_receipt(anchor, row)
    return row


def pair_file_hashes(folder):
    return {name: digest(folder / name) if (folder / name).is_file() else ""
            for name in FROZEN_PAIR_FILES}


def freeze(stage, targets=None):
    """Freeze the exact inputs and recipe before allowing worker dispatch."""
    directory = stage_dir(stage)
    plan = directory / "PLAN.sha256"
    with locked(directory / ".freeze.lock"):
        rows = []
        for task in source_rows(stage, targets):
            anchor, source = source_paths(task)
            source_receipt(task, anchor, source)
            files = pair_file_hashes(source)
            rows.append(dict(task_id=len(rows) + 1, **task,
                             source_pair_sha256=files["pair.tsv"],
                             source_observations_sha256=files["observations.tsv"],
                             **{f"source_{name.removesuffix('.tsv')}_sha256": sha
                                for name, sha in files.items()
                                if name not in ("pair.tsv", "observations.tsv")}))
        assert rows and len(rows) == len({r["seed"] for r in rows})
        manifest = directory / "task_manifest.tsv"
        if plan.is_file():
            batch.check_seal(plan)
            assert read(manifest) == [{k: str(v) for k, v in row.items()} for row in rows]
        else:
            write(manifest, rows)
            batch.write_seal(plan, [manifest])
        return read(manifest)


class RecoveryRefits(ArrayRefits):
    """Use the reviewed solver with preregistered starts for the three hard slots."""

    def __init__(self, anchor, task, original_rows):
        super().__init__(anchor, task["parameter"])
        self.task = task
        self.original_rows = {r["attempt"]: r for r in original_rows}

    def perturb(self, vector):
        y = vector.copy()
        k = self.conf.idx["class_log_odds"]
        y[k] += .008 if y[k] < .85 else -.008
        return y

    def archived_attempt(self, case, arm, phase):
        return self.original_rows.get(f"{case.seed}_{arm[0]}_{phase}")

    def hard_candidates(self, case, arm, step):
        j = int(self.task["replicate"])
        if j in (545, 789):
            archived = self.archived_attempt(case, "unrestricted", "reserve_1")
            assert archived["outcome"] == "qualified"
            x = self.conf.vector(archived)
            return [("Perturbed archived unrestricted reserve winner", self.perturb(x)),
                    ("Archived unrestricted reserve winner", x)]

        if arm == "restricted":
            archived = self.archived_attempt(case, arm, "reserve_1")
            if step == 2:
                return [("Archived restricted reserve floor", self.conf.vector(archived))]
            recent = next((r for r in self.rows[case.seed, arm]
                           if r["attempt"].endswith("_reserve_3") and r["outcome"] == "qualified"), None)
            choices = [("Perturbed supplemental restricted winner", self.perturb(self.conf.vector(recent)))] if recent else []
            for row in feasible_rows(self.original_rows.values()):
                if row["arm"] == arm and row["attempt"] != archived["attempt"]:
                    vector = self.conf.vector(row)
                    if min(exact_margins(self.model, self.conf.unmap(vector)[0])) > 0:
                        choices.append(("Distinct archived restricted interior endpoint", vector))
            return choices

        _, qualifying = self.status(case, "restricted")
        qualified_recovery = [row for row in qualifying if row["attempt"].endswith(("_reserve_3", "_reserve_4"))]
        archived = self.archived_attempt(case, "unrestricted", "main_2")
        assert archived is not None
        options = [("Archived unrestricted second main floor", self.conf.vector(archived))]
        if qualified_recovery:
            embedded = ("Embedded supplemental restricted winner", self.conf.vector(qualified_recovery[0]))
            first = next((r["source"] for r in read(self.out / "dispatches.tsv")
                          if r["arm"] == arm and r["attempt"].endswith("_reserve_3")), "")
            if step == 2 or "unrestricted" in first:
                options.insert(0, embedded)
            else:
                options.append(embedded)
        return [*options, *((f"Perturbed {label.lower()}", self.perturb(vector))
                            for label, vector in options)]

    def candidates(self, case, arm, kind, step):
        if self.current_start is not None or self.task["parameter"] != "p_mis_base":
            return super().candidates(case, arm, kind, step)
        fixed = self.conf.constraints(*case.fit_target(arm))
        previous = [self.run.start(row) for row in read(self.out / "dispatches.tsv") if row["arm"] == arm]
        for label, vector in self.hard_candidates(case, arm, step):
            projected = apply_fixed(vector, fixed)
            if (all(active_distance(self.conf, projected, prior, fixed) > MATERIAL_SEPARATION
                    for prior in previous) and
                    min(exact_margins(self.model, self.conf.unmap(projected)[0])) >= 0):
                return label, projected
        return super().candidates(case, arm, kind, step)


def validate_result(result, nest):
    if result["status"] == "unresolved":
        assert result["statistic"] == ""
        return
    assert result["status"] == "verified" and str(result["nested"]) == "True"
    assert all(int(result[f"{arm}_qualified_starts"]) >= 2 for arm in batch.ARMS)
    assert float(result["statistic"]) == max(0., float(result["signed_score_rise"]))
    assert all(float(result[key]) >= -batch.NEAR_EQUAL for key in ("signed_floor_rise", "signed_score_rise"))
    assert float(result["independent_likelihood_error"]) < 2e-7
    assert len(nest) == 2 and all(float(r["absolute_score_error"]) <= 1e-7 and
                                   float(r["maximum_prediction_error"]) <= 1e-10 and
                                   float(r["maximum_margin_error"]) <= 1e-12 for r in nest)


def copy_inputs(source, dest):
    """Only the continuation copy is mutable; a failed clone leaves no partial inputs."""
    if not dest.exists():
        dest.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=dest.parent) as tmp:
            copy = Path(tmp) / "pair"
            copytree(source, copy)
            copy.rename(dest)


def replay_endpoint(fit, case, entry):
    vector = fit.conf.vector(entry)
    fixed = fit.conf.constraints(*case.fit_target(entry["arm"]))
    assert np.array_equal(vector, apply_fixed(vector, fixed)), entry["attempt"]
    parameters = fit.conf.unmap(vector)[0]
    independent_score(fit.model, parameters, entry)
    if entry["outcome"] == "qualified":
        assert min(exact_margins(fit.model, parameters)) >= 0
    fit.rows[case.seed, entry["arm"]].append(entry)


def worker_run(task, anchor, source, dest, old):
    began = cpu()
    stage_old = {name: read(source / name) for name in LEDGERS}
    copy_inputs(source, dest)
    for filename, rows in stage_old.items():
        assert read(dest / filename)[:len(rows)] == rows
    assert digest(dest / "pair.tsv") == task["source_pair_sha256"]
    assert digest(dest / "observations.tsv") == task["source_observations_sha256"]
    assert digest(dest / "observations_receipt.tsv") == task["source_observations_receipt_sha256"]
    original = stage_old["refit_endpoints.tsv"]
    continued = read(dest / "refit_endpoints.tsv")[len(original):]
    fit = RecoveryRefits(anchor, task, original)
    fit.out = dest
    fit.new = read(dest / "refit_budget_ledger.tsv")
    frozen = next(r for r in read(anchor / "seed_manifest.tsv") if r["replicate"] == task["replicate"])
    assert frozen["seed"] == task["seed"] and fit.value == float(task["value"])
    arrays, generated, checksum = batch.dataset(fit.model, fit.anchor, frozen, dest)
    assert generated is None and checksum == old["observations_sha256"]
    case = Case(dict(frozen, value=fit.value), arrays, dest)
    plans = []
    with bound_observations(fit.model, arrays):
        for entry in original:
            replay_endpoint(fit, case, entry)
        original_replay = fit.audit_pair(case)
        assert original_replay["status"] == old["status"]
        assert str(original_replay["nested"]) == old["nested"]
        assert all(original_replay[f"{arm}_qualified_starts"] == int(old[f"{arm}_qualified_starts"])
                   for arm in batch.ARMS)
        for entry in continued:
            replay_endpoint(fit, case, entry)
        replay = fit.audit_pair(case)
        start = 2 if task["parameter"] == "p_mis_base" else 1
        for arm in batch.ARMS:
            count = int(task[f"{arm}_requested"])
            for step in range(start, start + count):
                attempt = f"{case.seed}_{arm[0]}_reserve_{step + 1}"
                plans.append((arm, attempt))
                if replay[f"{arm}_qualified_starts"] >= 2 and (arm == "restricted" or replay["nested"]):
                    continue
                prior_failures = read(dest / "start_failures.tsv")
                if all(row["attempt"] != attempt for row in prior_failures):
                    fit.dispatch(case, arm, "reserve", step)
                    replay = fit.audit_pair(case)

    previous = stage_old["dispatches.tsv"]
    after = read(dest / "dispatches.tsv")
    assert after[:len(previous)] == previous
    added = after[len(previous):]
    keys = [(r["arm"], r["attempt"]) for r in added]
    assert len(keys) == len(set(keys)) and set(keys) <= set(plans)
    for idx, row in enumerate(added):
        arm = row["arm"]
        fixed = fit.conf.constraints(*case.fit_target(arm))
        vector = fit.run.start(row)
        assert np.array_equal(vector, apply_fixed(vector, fixed))
        earlier = [fit.run.start(r) for r in previous + added[:idx] if r["arm"] == arm]
        assert all(active_distance(fit.conf, vector, prior, fixed) > MATERIAL_SEPARATION for prior in earlier)
    assert digest(dest / "observations.tsv") == task["source_observations_sha256"]
    validate_result(replay, read(dest / "nesting_receipts.tsv"))
    write(dest / "recovery_pair.tsv", [dict(old, **replay)])
    execution = result_row(task, old["observations_sha256"], replay["status"],
                           replay["statistic"], replay["reason"], len(added), cpu() - began)
    write(dest / "recovery_execution.tsv", [execution])
    sealed = [dest / name for name in (*FROZEN_PAIR_FILES, "recovery_pair.tsv", "recovery_execution.tsv")
              if (dest / name).is_file()]
    batch.write_seal(dest / "RECEIPT.sha256", sealed)


def result_row(task, arrays_hash, status, statistic, reason, starts=0, seconds=0):
    return dict(parameter=task["parameter"], value=task["value"], replicate=task["replicate"], seed=task["seed"],
                observations_sha256=arrays_hash, file_sha256=task["source_observations_sha256"],
                old_status="unresolved", new_status=status, statistic=statistic, reason=reason,
                added_starts=starts, new_cpu_seconds=seconds, task_id=task["task_id"],
                source_anchor=task["source_anchor"], source_archive=task["source_archive"], block=task["block"],
                restricted_requested=task["restricted_requested"], unrestricted_requested=task["unrestricted_requested"])


def pair_folder(directory, task):
    return pair_dir(directory / task["source_anchor"], task["parameter"], int(task["replicate"]))


def run_pair(stage):
    directory = stage_dir(stage)
    task_id = int(os.environ["SLURM_ARRAY_TASK_ID"])
    assert os.environ["SLURM_CPUS_PER_TASK"] == "1"
    assert all(os.environ.get(key) == "1" for key in
               ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"))
    batch.check_seal(directory / "PLAN.sha256")
    task = read(directory / "task_manifest.tsv")[task_id - 1]
    assert int(task["task_id"]) == task_id
    anchor, source = source_paths(task)
    old = source_receipt(task, anchor, source)
    for name, sha in pair_file_hashes(source).items():
        assert sha == task[f"source_{name.removesuffix('.tsv')}_sha256"]
    dest = pair_folder(directory, task)
    with locked(directory / "locks" / f"{task_id}.lock"):
        if (dest / "RECEIPT.sha256").is_file():
            batch.check_seal(dest / "RECEIPT.sha256")
        else:
            worker_run(task, anchor, source, dest, old)


def collect(stage):
    directory = stage_dir(stage)
    with locked(directory / ".collect.lock"):
        receipt = directory / "COLLECT.sha256"
        result_path = directory / "recovery_results.tsv"
        if receipt.is_file():
            batch.check_seal(receipt)
            return read(result_path)
        batch.check_seal(directory / "PLAN.sha256")
        tasks = read(directory / "task_manifest.tsv")
        submitted, = read(directory / "submission.tsv")
        assert int(submitted["tasks"]) == len(tasks)
        charge = accounting(directory, submitted["array"], len(tasks))
        missing = 0
        rows = []
        for task in tasks:
            dest = pair_folder(directory, task)
            if not (dest / "RECEIPT.sha256").is_file():
                missing += 1
                anchor, source = source_paths(task)
                old = source_receipt(task, anchor, source)
                rows.append(result_row(task, old["observations_sha256"], "unresolved", "",
                                       "No sealed recovery receipt"))
                continue
            batch.check_seal(dest / "RECEIPT.sha256")
            row, = read(dest / "recovery_execution.tsv")
            result, = read(dest / "recovery_pair.tsv")
            for key in ("task_id", "parameter", "value", "replicate", "seed", "source_anchor",
                        "source_archive", "block", "restricted_requested", "unrestricted_requested"):
                assert row[key] == task[key]
            for key in ("parameter", "replicate", "seed"):
                assert result[key] == task[key]
            assert int(row["added_starts"]) <= sum(int(task[f"{arm}_requested"]) for arm in batch.ARMS)
            assert row["new_status"] == result["status"] and row["statistic"] == result["statistic"]
            assert row["observations_sha256"] == result["observations_sha256"]
            assert digest(dest / "observations.tsv") == row["file_sha256"] == task["source_observations_sha256"]
            assert digest(dest / "pair.tsv") == task["source_pair_sha256"]
            validate_result(result, read(dest / "nesting_receipts.tsv"))
            rows.append(row)
        charge.update(verified=sum(row["new_status"] == "verified" for row in rows),
                      unresolved=sum(row["new_status"] == "unresolved" for row in rows),
                      missing_receipts=missing,
                      new_optimizer_starts=sum(int(row["added_starts"]) for row in rows),
                      quality_pass=missing == charge["red_task_nonzero_exits"] == 0)
        write(result_path, rows)
        write(directory / "accounting.tsv", [charge])
        batch.write_seal(receipt, [result_path, directory / "PLAN.sha256", directory / "accounting.tsv",
                                   directory / "submission.tsv", directory / "slurm_accounting.tsv"])
        return read(result_path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("manifest", "preflight", "pair", "collect"))
    parser.add_argument("stage", type=int, choices=SPECS)
    parser.add_argument("targets", nargs="*")
    args = parser.parse_args()
    if args.mode == "manifest":
        print(f"Validated {len(list(source_rows(args.stage, args.targets or None)))} archived source slots.")
    elif args.mode == "preflight":
        print(f"Froze {len(freeze(args.stage, args.targets or None))} recovery tasks.")
    elif args.mode == "pair":
        run_pair(args.stage)
    else:
        print(f"Reconciled {len(collect(args.stage))} frozen recovery tasks.")

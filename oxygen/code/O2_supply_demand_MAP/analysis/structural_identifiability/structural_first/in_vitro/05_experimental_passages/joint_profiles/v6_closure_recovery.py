"""Recover unresolved buffer_smax pairs from the sealed V6 targeted confirmation."""

import argparse
import os
from pathlib import Path
import shlex
import sys

import calibrate_bootstrap as batch
from scan import ARCHIVES, ROOT, digest, read, write
from v6_confirm_endpoints import scheduler
from v6_pair_array import locked, pair_dir
from v6_precision_followup import STATIC_FILES, utc
from v6_precision_pairs import recover
from v6_target_recovery import accounting

SEALED = ARCHIVES / "20261204_v6_targeted_confirmation_01"
OUT = ARCHIVES / "20261204_v6_closure_confirmation_01"
RECOVERY = OUT / "recovery"
ANCHOR = "a22_buffer_smax_upper"
TARGETS = {ANCHOR: 19}
SIZE = TARGETS[ANCHOR]
FRESH = 16


def submit(script, mode, number, slots=0, after=""):
    tag = f"v6-close-1204-{mode}-{number:02d}"
    assert not scheduler("squeue", "--name", tag, "-h", "-o", "%F")
    root = Path(os.environ["V6_ROOT"])
    command = [sys.executable, "-Bu", str(Path(__file__).with_name(script)), mode, str(number)]
    shell = (f"set -e; export V6_ROOT={shlex.quote(str(root))}; "
             f"source {shlex.quote(str(root / 'ops/runtime.sh'))}; exec {shlex.join(command)}")
    args = ["--parsable", "--account=tao.li2", "--partition=red", "--qos=xxlarge",
            "--ntasks=1", "--cpus-per-task=1", "--mem=2G" if slots else "--mem=4G",
            "--time=12:00:00", "--chdir", str(ROOT), "--job-name", tag, "--open-mode=append",
            "--output", str(OUT / "logs" / (tag + ("-%A_%a.out" if slots else "-%j.out")))]
    if slots:
        args.append(f"--array=1-{slots}")
    if after:
        args.append(f"--dependency={after}")
    job = scheduler("sbatch", *args, f"--wrap={shell}").split(";")[0]
    assert job.isdigit()
    return job


def manifest():
    batch.check_seal(SEALED / "FINAL.sha256")
    stage = SEALED / "stages" / "stage_02"
    spec, = [row for row in read(stage / "anchors.tsv") if row["anchor"] == ANCHOR]
    stat, = [row for row in read(SEALED / "precision_audit.tsv") if row["anchor"] == ANCHOR]
    assert (spec["parameter"], float(spec["value"])) == ("buffer_smax", .9)
    anchor = SEALED / "anchors" / ANCHOR
    old = ARCHIVES / spec["packet"]
    for directory, expected in ((anchor, spec["input_sha256"]), (old, spec["source_sha256"])):
        batch.check_seal(directory / "FREEZE.sha256")
        assert digest(directory / "FREEZE.sha256") == expected
    assert all(digest(old / f) == digest(anchor / f) for f in STATIC_FILES)

    ordered_slots = read(anchor / "seed_manifest.tsv")
    slots = {int(row["replicate"]): row for row in ordered_slots}
    inherited = int(spec["inherited_slots"])
    assert len(slots) == len(ordered_slots) == int(stat["pooled_total"]) == 1599
    assert inherited == 199 and ordered_slots[:inherited] == read(old / "seed_manifest.tsv")
    original = [row for row in read(anchor / "prior_pairs.tsv") if row["status"] == "unresolved"]
    frozen_stage = [row for row in read(stage / "pair_dispositions.tsv") if row["anchor"] == ANCHOR]
    assert len(frozen_stage) == int(stat["fresh_total"]) == 1400
    fresh = [row for row in frozen_stage if row["result"] == "unresolved"]
    assert len(fresh) == int(stat["fresh_unresolved"]) == FRESH
    assert len(original) + len(fresh) == int(stat["pooled_unresolved"]) == SIZE

    rows = []
    for rows_to_recover, origin, block in ((original, old, "inherited"), (fresh, anchor, "fresh")):
        for record in sorted(rows_to_recover, key=lambda row: int(row["replicate"])):
            index = int(record["replicate"])
            assert (index > inherited) == (block == "fresh")
            if block == "fresh":
                assert record["seal_sha256"] == spec["input_sha256"]
            source = pair_dir(origin, spec["parameter"], index)
            result, = read(source / "pair.tsv")
            if block == "inherited":
                assert result == record
            batch.pair_receipt(origin, result)
            assert result["seed"] == slots[index]["seed"] == record["seed"]
            assert int(result["replicate"]) == index and result["status"] == "unresolved"
            assert float(result["fixed_value"]) == float(spec["value"])
            rows.append(dict(task_id=len(rows) + 1, anchor=ANCHOR, parameter=spec["parameter"],
                             value=spec["value"], replicate=index, seed=result["seed"], block=block,
                             source=str(source.relative_to(ARCHIVES)),
                             source_pair_sha256=digest(source / "pair.tsv"),
                             source_observations_sha256=digest(source / "observations.tsv"),
                             anchor_seal_sha256=spec["input_sha256"]))
    assert len(rows) == len({r["seed"] for r in rows}) == len({r["replicate"] for r in rows}) == SIZE
    return rows


def recovery_folder(task):
    return pair_dir(RECOVERY / task["anchor"], task["parameter"], int(task["replicate"]))


def audit_recovery(task, destination):
    rec, = read(destination / "recovery_execution.tsv")
    result, = read(destination / "recovery_pair.tsv")
    assert rec["source_anchor"] == task["anchor"] and int(rec["task_id"]) == int(task["task_id"])
    assert result["seed"] == rec["seed"] == task["seed"] and result["status"] == rec["new_status"]
    assert rec["old_status"] == "unresolved" and rec["new_status"] in ("verified", "unresolved")
    assert int(result["replicate"]) == int(rec["replicate"]) == int(task["replicate"])
    assert rec["statistic"] == result["statistic"]
    assert (digest(destination / "observations.tsv") == rec["file_sha256"]
            == task["source_observations_sha256"])
    source = ARCHIVES / task["source"]
    assert digest(source / "pair.tsv") == task["source_pair_sha256"]
    old, = read(source / "pair.tsv")
    assert rec["observations_sha256"] == result["observations_sha256"] == old["observations_sha256"]
    original = read(source / "dispatches.tsv")
    dispatches = read(destination / "dispatches.tsv")
    added = dispatches[len(original):]
    assert dispatches[:len(original)] == original
    assert len(added) == int(rec["added_starts"]) <= len(batch.ARMS)
    assert len({row["arm"] for row in added}) == len(added)
    assert all(row["arm"] in batch.ARMS and row["phase"] == "reserve"
               and row["attempt"].endswith("_reserve_2") for row in added)
    if result["status"] == "verified":
        assert result["nested"] == "True" and float(result["independent_likelihood_error"]) < 2e-7
        assert all(int(result[arm + "_qualified_starts"]) >= 2 for arm in batch.ARMS)
        assert float(result["statistic"]) == max(0., float(result["signed_score_rise"]))
    return rec


def worker():
    assert all(os.getenv(key) == "1" for key in ("SLURM_CPUS_PER_TASK", "OPENBLAS_NUM_THREADS",
                                                 "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"))
    batch.check_seal(RECOVERY / "PLAN.sha256")
    task_id = int(os.environ["SLURM_ARRAY_TASK_ID"])
    assert 1 <= task_id <= SIZE
    task = read(RECOVERY / "task_manifest.tsv")[task_id - 1]
    assert int(task["task_id"]) == task_id
    source = ARCHIVES / task["source"]
    anchor = SEALED / "anchors" / task["anchor"]
    batch.check_seal(anchor / "FREEZE.sha256")
    assert digest(anchor / "FREEZE.sha256") == task["anchor_seal_sha256"]
    assert digest(source / "pair.tsv") == task["source_pair_sha256"]
    assert digest(source / "observations.tsv") == task["source_observations_sha256"]
    index = int(task["replicate"])
    slot = read(anchor / "seed_manifest.tsv")[index - 1]
    assert int(slot["replicate"]) == index and slot["seed"] == task["seed"]
    destination = recovery_folder(task)
    staging = destination.with_name(destination.name + "-inflight")
    with locked(RECOVERY / "locks" / f"{task_id}.lock"):
        if destination.exists():
            audit_recovery(task, destination)
            return
        if not (staging / "recovery_execution.tsv").exists():
            if staging.exists():
                raise RuntimeError(f"An interrupted recovery for task {task_id} has optimizer "
                                   "evidence that must be reconciled before continuing.")
            result = recover(anchor, source, staging, index, slot)
            assert result["file_sha256"] == task["source_observations_sha256"]
            write(staging / "recovery_execution.tsv",
                  [dict(result, source_anchor=task["anchor"], task_id=task_id)])
        audit_recovery(task, staging)
        staging.rename(destination)


def launch():
    (OUT / "logs").mkdir(parents=True, exist_ok=True)
    with locked(OUT / ".controller.lock"):
        receipt = RECOVERY / "submission.tsv"
        if receipt.exists():
            existing, = read(receipt)
            assert int(existing["tasks"]) == SIZE
            batch.check_seal(RECOVERY / "PLAN.sha256")
            print(f"Frozen recovery already submitted in RED array {existing['array']}.", flush=True)
            return existing["array"]
        if not (RECOVERY / "PLAN.sha256").exists():
            write(RECOVERY / "task_manifest.tsv", manifest())
            batch.write_seal(RECOVERY / "PLAN.sha256", [RECOVERY / "task_manifest.tsv"])
        batch.check_seal(RECOVERY / "PLAN.sha256")
        intent = RECOVERY / "submission_intent.tsv"
        if intent.exists():
            raise RuntimeError("A previous recovery submission was interrupted. "
                               "Reconcile the RED job before submitting again.")
        write(intent, [dict(tasks=SIZE, qos="xxlarge", submitted_utc=utc())])
        job = submit(Path(__file__).name, "recover", 0, slots=SIZE)
        write(receipt, [dict(array=job, tasks=SIZE, qos="xxlarge", submitted_utc=utc())])
        print(f"Submitted {SIZE} frozen recovery tasks in RED array {job}.", flush=True)
        return job


def collect_recovery():
    batch.check_seal(RECOVERY / "PLAN.sha256")
    job, = read(RECOVERY / "submission.tsv")
    assert int(job["tasks"]) == SIZE
    charge = accounting(RECOVERY, job["array"], SIZE)
    tasks = read(RECOVERY / "task_manifest.tsv")
    rows = [audit_recovery(task, recovery_folder(task)) for task in tasks]
    assert len(rows) == SIZE and charge["red_task_nonzero_exits"] == 0
    charge.update(verified=sum(r["new_status"] == "verified" for r in rows),
                  unresolved=sum(r["new_status"] == "unresolved" for r in rows),
                  new_optimizer_starts=sum(int(r["added_starts"]) for r in rows))
    write(OUT / "pair_recovery.tsv", rows)
    write(RECOVERY / "accounting.tsv", [charge])
    return rows


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode", choices=("launch", "recover", "collect"))
    cli.add_argument("number", nargs="?", default=0, type=int)
    args = cli.parse_args()
    if args.mode == "launch":
        launch()
    elif args.mode == "recover":
        worker()
    else:
        with locked(OUT / ".controller.lock"):
            results = collect_recovery()
        print(f"Reconciled {len(results)} frozen recovery receipts.", flush=True)

"""Replay selected unresolved V6 pairs on their original frozen observations."""

import argparse
import os
from pathlib import Path
import shlex
import sys

import calibrate_bootstrap as batch
from scan import ARCHIVES, ROOT, digest, read, write
from v6_confirm_endpoints import scheduler
from v6_pair_array import locked, pair_dir
from v6_precision_followup import OUT as SEALED, STATIC_FILES, slurm_cpu, utc
from v6_precision_pairs import recover

OUT = ARCHIVES / "20261204_v6_targeted_confirmation_01"
TARGETS = {
    "a04_gamma_growth_lower": 16,
    "a12_k_o_mis_upper": 19,
    "a15_buffer_smax_upper": 21,
    "a20_n_O_lower": 24,
}
RECOVERY = OUT / "recovery"


def submit(script, mode, number, slots=0, after=""):
    tag = f"v6-target-1204-{mode}-{number:02d}"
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


def accounting(directory, job, count):
    raw = scheduler("sacct", "-n", "-P", "-j", job,
                    "--format=JobID%32,JobIDRaw%32,State,ExitCode,ElapsedRaw,TotalCPU,AllocCPUS")
    path = directory / "slurm_accounting.tsv"
    path.write_text("job_id\traw_job_id\tstate\texit_code\telapsed_seconds\ttotal_cpu\tallocated_cpus\n"
                    + raw.replace("|", "\t") + "\n")
    expected = {f"{job}_{i}" for i in range(1, count + 1)}
    actual = [r for r in read(path) if r["job_id"] in expected]
    assert len(actual) == count and {r["job_id"] for r in actual} == expected
    assert all(r["allocated_cpus"] == "1" for r in actual)
    terminal = {"COMPLETED", "FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY", "NODE_FAIL",
                "BOOT_FAIL", "PREEMPTED", "DEADLINE", "REVOKED", "SPECIAL_EXIT"}
    assert all(r["state"].split()[0].rstrip("+") in terminal for r in actual)
    return dict(array=job, tasks=count, red_task_nonzero_exits=sum(
                    r["state"] != "COMPLETED" or r["exit_code"] != "0:0" for r in actual),
                red_core_hours=sum(slurm_cpu(r["total_cpu"]) for r in actual) / 3600)


def manifest():
    batch.check_seal(SEALED / "FINAL.sha256")
    rows = []
    specs = {r["anchor"]: r for r in read(SEALED / "anchors.tsv")}
    previous = {r["anchor"]: r for r in read(SEALED / "precision_audit.tsv")}
    for label, count in TARGETS.items():
        spec, stat = specs[label], previous[label]
        anchor = SEALED / "anchors" / label
        old = ARCHIVES / spec["packet"]
        batch.check_seal(anchor / "FREEZE.sha256")
        batch.check_seal(old / "FREEZE.sha256")
        assert all(digest(old / f) == digest(anchor / f) for f in STATIC_FILES)
        slots = {int(r["replicate"]): r for r in read(anchor / "seed_manifest.tsv")}
        original = {int(r["replicate"]): old for r in read(anchor / "prior_pairs.tsv") if r["status"] == "unresolved"}
        fresh = {int(r["replicate"]): anchor for r in read(anchor / "admission.tsv") if r["state"] == "unresolved"}
        assert not (original.keys() & fresh.keys())
        assert len(original) + len(fresh) == count == int(stat["pooled_unresolved"])
        for idx, archive in sorted((original | fresh).items()):
            source = pair_dir(archive, spec["parameter"], idx)
            result, = read(source / "pair.tsv")
            batch.pair_receipt(archive, result)
            assert result["seed"] == slots[idx]["seed"] and int(result["replicate"]) == idx
            assert result["status"] == "unresolved"
            rows.append(dict(task_id=len(rows) + 1, anchor=label, parameter=spec["parameter"],
                             value=spec["value"], replicate=idx, seed=result["seed"],
                             source=str(source.relative_to(ARCHIVES)), source_pair_sha256=digest(source / "pair.tsv"),
                             source_observations_sha256=digest(source / "observations.tsv"),
                             anchor_seal_sha256=digest(anchor / "FREEZE.sha256")))
    assert len(rows) == len({r["seed"] for r in rows}) == 80
    return rows


def recovery_folder(task):
    return pair_dir(RECOVERY / task["anchor"], task["parameter"], int(task["replicate"]))


def worker():
    assert os.environ["SLURM_CPUS_PER_TASK"] == os.environ["OPENBLAS_NUM_THREADS"] == os.environ["OMP_NUM_THREADS"] == "1"
    batch.check_seal(RECOVERY / "PLAN.sha256")
    index = int(os.environ["SLURM_ARRAY_TASK_ID"])
    task = read(RECOVERY / "task_manifest.tsv")[index - 1]
    assert int(task["task_id"]) == index
    source = ARCHIVES / task["source"]
    anchor = SEALED / "anchors" / task["anchor"]
    assert digest(anchor / "FREEZE.sha256") == task["anchor_seal_sha256"]
    assert digest(source / "pair.tsv") == task["source_pair_sha256"]
    assert digest(source / "observations.tsv") == task["source_observations_sha256"]
    idx = int(task["replicate"])
    slot = read(anchor / "seed_manifest.tsv")[idx - 1]
    assert int(slot["replicate"]) == idx and slot["seed"] == task["seed"]
    dest = recovery_folder(task)
    with locked(RECOVERY / "locks" / f"{index}.lock"):
        if (dest / "recovery_execution.tsv").is_file():
            return
        result = recover(anchor, source, dest, idx, slot)
        assert result["file_sha256"] == task["source_observations_sha256"]
        write(dest / "recovery_execution.tsv", [dict(result, source_anchor=task["anchor"], task_id=index)])


def launch():
    (OUT / "logs").mkdir(parents=True, exist_ok=True)
    with locked(OUT / ".controller.lock"):
        assert not (RECOVERY / "submission.tsv").exists()
        if not (RECOVERY / "PLAN.sha256").exists():
            write(RECOVERY / "task_manifest.tsv", manifest())
            batch.write_seal(RECOVERY / "PLAN.sha256", [RECOVERY / "task_manifest.tsv"])
        batch.check_seal(RECOVERY / "PLAN.sha256")
        job = submit(Path(__file__).name, "recover", 0, slots=80)
        write(RECOVERY / "submission.tsv", [dict(array=job, tasks=80, qos="xxlarge", submitted_utc=utc())])
        print(f"Submitted 80 frozen recovery tasks in RED array {job}.", flush=True)


def collect_recovery():
    batch.check_seal(RECOVERY / "PLAN.sha256")
    job, = read(RECOVERY / "submission.tsv")
    charge = accounting(RECOVERY, job["array"], 80)
    rows = []
    for task in read(RECOVERY / "task_manifest.tsv"):
        dest = recovery_folder(task)
        rec, = read(dest / "recovery_execution.tsv")
        result, = read(dest / "recovery_pair.tsv")
        assert rec["source_anchor"] == task["anchor"] and rec["task_id"] == task["task_id"]
        assert result["seed"] == rec["seed"] == task["seed"] and result["status"] == rec["new_status"]
        assert digest(dest / "observations.tsv") == rec["file_sha256"] == task["source_observations_sha256"]
        if result["status"] == "verified":
            assert result["nested"] == "True"
            assert float(result["independent_likelihood_error"]) < 2e-7
            assert all(int(result[a + "_qualified_starts"]) >= 2 for a in batch.ARMS)
        rows.append(rec)
    assert len(rows) == 80 and charge["red_task_nonzero_exits"] == 0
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

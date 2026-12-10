"""Bind immutable historical data to separate screening or confirmation draws."""

from collections import Counter
import os
from pathlib import Path
import shlex
from shutil import copyfile
import sys

import calibrate_bootstrap as batch
from scan import ARCHIVES, ROOT, digest, read, write
from v6_confirm_endpoints import scheduler
from v6_pair_array import locked, pair_dir
import v6_precision_followup as history
from v6_precision_pairs import execute, precision
from v6_remaining_runtime import extended_prior
import v6_seven_fresh as prior_runtime
from v6_seven_recovery import validate_result
from v6_target_recovery import accounting


OUT = ARCHIVES / "20261205_v6_endpoint_routes_01"
SEALED = ARCHIVES / "20261205_v6_seven_confirmation_01"
ROOT_SEED = 2046120502
MAX_NEW = 16000
MAX_TOTAL = 1599 + MAX_NEW
MODULE = "v6_endpoint_routes.py"


def stage_dir(number):
    return OUT / "stages" / f"stage_{number:02d}"


def apply_receipts(records, slots, source, overlays):
    """Append only verified adjudications to the original historical ledger."""
    by_id = {int(row["replicate"]): row for row in records}
    amendments = []
    for directory in overlays:
        batch.check_seal(directory / "COLLECT.sha256")
        quality, = read(directory / "accounting.tsv")
        assert quality["quality_pass"] == "True"
        for summary in read(directory / "recovery_results.tsv"):
            if (summary["source_archive"], summary["source_anchor"]) != (source.parents[1].name, source.name):
                continue
            if summary["new_status"] != "verified":
                continue
            index = int(summary["replicate"])
            old = by_id[index]
            folder = pair_dir(directory / source.name, summary["parameter"], index)
            new_overlay = (folder / "ROUTE.sha256").is_file()
            receipt = folder / ("ROUTE.sha256" if new_overlay else "RECEIPT.sha256")
            batch.check_seal(receipt)
            result, = read(folder / ("route_pair.tsv" if new_overlay else "recovery_pair.tsv"))
            validate_result(result, read(folder / "nesting_receipts.tsv"))
            assert old["status"] == "unresolved" and result["status"] == "verified"
            assert result["seed"] == old["seed"] == slots[index - 1]["seed"] == summary["seed"]
            assert float(result["statistic"]) == float(summary["statistic"])
            assert result["observations_sha256"] == old["observations_sha256"] == summary["observations_sha256"]
            assert digest(folder / "observations.tsv") == summary["file_sha256"]
            by_id[index] = {key: result[key] for key in old}
            amendments.append(dict(replicate=index, seed=result["seed"], statistic=result["statistic"],
                                   observation_sha256=result["observations_sha256"], seal_sha256=digest(receipt)))
    assert len(amendments) == len({row["replicate"] for row in amendments})
    return [by_id[i] for i in sorted(by_id)], amendments


def freeze(run, point, side, number, phase, count, archived=None, overlays=()):
    """Use the pre-screen historical pool for both phases and never inherit pilot pairs."""
    name, value, coordinate = point["parameter"], float(point["value"]), float(point["coordinate"])
    assert (phase == "Screening" and count == 600) or (phase == "Confirmation" and 0 < count <= MAX_NEW)
    assert abs(run.conf.target_coordinate(name, value) - coordinate) < 1e-12
    source = (ARCHIVES / point["packet"]).resolve()
    assert source.is_relative_to(ARCHIVES.resolve()) and not source.is_relative_to(OUT.resolve())
    batch.check_seal(source / "FREEZE.sha256")
    inherited = 1599 if archived else 199
    anchor = f"a{number:02d}_{name}_{side.lower()}"
    dest = OUT / "anchors" / anchor
    ready = read(dest / "prepared.tsv")
    if ready:
        row, = ready
        batch.check_seal(dest / "FREEZE.sha256")
        assert digest(dest / "FREEZE.sha256") == row["input_sha256"]
        assert int(row["draws"]) == count and row["phase"] == phase and float(row["value"]) == value
        return row
    if archived:
        directory, label, stats = archived
        assert source == (directory / "anchors" / label).resolve()
        generator, slots, prior = extended_prior(source, stats, directory, label, name)
    else:
        assert not overlays
        generator = source
        slots = history.original_slots(source, name)
        prior = history.archive_records(source, name, slots)
    assert len(slots) == inherited
    prior, amendments = apply_receipts(prior, slots, source, overlays)
    replayed = history.audit_observed(generator, run, name, value, domain=side if coordinate in (0, 1) else "")
    manifest = list(slots)
    seen = prior_runtime.historical_seed_index()
    for directory in (SEALED, OUT):
        for file in directory.glob("anchors/*/seed_manifest.tsv"):
            if file.parent != dest:
                for item in read(file):
                    for key in ("seed", "state_sha256"):
                        seen[key].add(item[key])
    for j in range(inherited + 1, inherited + count + 1):
        entropy = [ROOT_SEED, MAX_TOTAL, number, j]
        seed = ROOT_SEED * 10000000 + number * 20000 + j
        state = batch.state_hash(entropy)
        assert str(seed) not in seen["seed"] and state not in seen["state_sha256"]
        seen["seed"].add(str(seed))
        seen["state_sha256"].add(state)
        manifest.append(dict(parameter=name, root_seed=ROOT_SEED, batch_size=MAX_TOTAL, anchor_code=number,
                             replicate=j, seed=seed, rng="PCG64 via NumPy SeedSequence", state_sha256=state))
    dest.mkdir(parents=True, exist_ok=True)
    sealed = []
    for file in history.STATIC_FILES:
        assert digest(source / file) == digest(generator / file)
        copyfile(generator / file, dest / file)
        sealed.append(dest / file)
    tables = {"seed_manifest.tsv": manifest, "prior_pairs.tsv": prior, "generator_replay.tsv": [replayed],
              "prior_failure_count.tsv": [dict(failed=inherited-sum(r["status"] == "verified" for r in prior))],
              "parent_evidence.tsv": [dict(packet=point["packet"], seal_sha256=digest(source / "FREEZE.sha256"))]}
    if amendments:
        tables["recovery_overlay.tsv"] = amendments
    for filename, rows in tables.items():
        write(dest / filename, rows)
        sealed.append(dest / filename)
    batch.write_seal(dest / "FREEZE.sha256", sealed)
    row = dict(anchor=anchor, parameter=name, side=side, value=value, coordinate=coordinate, phase=phase,
               stage=number, draws=count, inherited_slots=inherited, total=inherited+count,
               input_sha256=digest(dest / "FREEZE.sha256"), packet=point["packet"])
    write(dest / "prepared.tsv", [row])
    return row


def submit(mode, number, count=0, after=""):
    tag = f"v6-route-1205-{mode}-{number:02d}"
    assert not scheduler("squeue", "--name", tag, "-h", "-o", "%F")
    root = Path(os.environ["V6_ROOT"])
    command = [sys.executable, "-Bu", str(Path(__file__).with_name(MODULE)), mode, str(number)]
    shell = (f"set -e; export V6_ROOT={shlex.quote(str(root))}; "
             f"source {shlex.quote(str(root / 'ops/runtime.sh'))}; exec {shlex.join(command)}")
    logs = OUT / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    args = ["--parsable", "--account=tao.li2", "--partition=red", "--qos=xxlarge", "--ntasks=1",
            "--cpus-per-task=1", "--mem=2G" if count else "--mem=4G", "--time=12:00:00",
            "--chdir", str(ROOT), "--job-name", tag, "--open-mode=append",
            "--output", str(logs / (tag + ("-%A_%a.out" if count else "-%j.out")))]
    if count:
        args.append(f"--array=1-{count}")
    if after:
        args.append(f"--dependency=afterany:{after}")
    job = scheduler("sbatch", *args, f"--wrap={shell}").split(";")[0]
    assert job.isdigit()
    return job


def stage_tasks(spec):
    number, count = int(spec["stage"]), int(spec["draws"])
    stage = stage_dir(number)
    stage.mkdir(parents=True, exist_ok=True)
    receipt = stage / "submission.tsv"
    existing = read(receipt)
    seal = stage / "PLAN.sha256"
    if existing:
        job, = existing
        batch.check_seal(seal)
        assert int(job["tasks"]) == count
    else:
        intent = stage / "submission_intent.tsv"
        if intent.exists():
            raise RuntimeError(f"Reconcile the prepared submission at {stage}")
        anchor = OUT / "anchors" / spec["anchor"]
        batch.check_seal(anchor / "FREEZE.sha256")
        assert digest(anchor / "FREEZE.sha256") == spec["input_sha256"]
        seeds = read(anchor / "seed_manifest.tsv")[int(spec["inherited_slots"]):]
        tasks = [dict(task_id=i, anchor=spec["anchor"], parameter=spec["parameter"], replicate=slot["replicate"],
                      seed=slot["seed"], total=spec["total"], seal_sha256=spec["input_sha256"])
                 for i, slot in enumerate(seeds, 1)]
        assert len(tasks) == count
        write(stage / "anchors.tsv", [spec])
        write(stage / "task_manifest.tsv", tasks)
        batch.write_seal(seal, [stage / name for name in ("anchors.tsv", "task_manifest.tsv", "release_gate.tsv")])
        write(intent, [dict(stage=number, tasks=count, phase=spec["phase"], plan_sha256=digest(seal), utc=history.utc())])
        array = submit("pair", number, count)
        job = dict(array=array, controller="", tasks=count, stage=number, qos="xxlarge", utc=history.utc())
        write(receipt, [job])
    if not job["controller"]:
        intent = stage / "controller_intent.tsv"
        if intent.exists():
            raise RuntimeError(f"Reconcile the prepared collector at {stage}")
        write(intent, [dict(array=job["array"], utc=history.utc())])
        job["controller"] = submit("control", number, after=job["array"])
        write(receipt, [job])
    return job


def run_pair(number):
    stage = stage_dir(number)
    batch.check_seal(stage / "PLAN.sha256")
    index = int(os.environ["SLURM_ARRAY_TASK_ID"])
    task = read(stage / "task_manifest.tsv")[index - 1]
    assert int(task["task_id"]) == index
    execute(OUT / "anchors" / task["anchor"], task)


def collect(number):
    stage = stage_dir(number)
    batch.check_seal(stage / "PLAN.sha256")
    sealed = stage / "COLLECT.sha256"
    with locked(stage / ".collect.lock"):
        if sealed.exists():
            batch.check_seal(sealed)
            return
        job, = read(stage / "submission.tsv")
        spec, = read(stage / "anchors.tsv")
        tasks = read(stage / "task_manifest.tsv")
        assert len(tasks) == int(job["tasks"]) == int(spec["draws"])
        charge = accounting(stage, job["array"], len(tasks))
        anchor = OUT / "anchors" / spec["anchor"]
        batch.check_seal(anchor / "FREEZE.sha256")
        prior = {int(row["replicate"]): row for row in read(anchor / "prior_pairs.tsv")}
        ledger = {row["replicate"]: row for row in read(anchor / "admission.tsv")}
        dispositions = []
        for task in tasks:
            index = int(task["replicate"])
            assert index not in prior
            folder = pair_dir(anchor, spec["parameter"], index)
            terminal = read(folder / "pair.tsv")
            execution = read(folder / "execution.tsv")
            state = ledger.get(task["replicate"], {}).get("state", "not_admitted")
            if terminal:
                record, = terminal
                batch.pair_receipt(anchor, record)
                assert (record["seed"], int(record["replicate"]), float(record["fixed_value"])) == (
                    task["seed"], index, float(spec["value"]))
                prior[index] = record
            elif state in ("admitted", "technical_failure"):
                prior[index] = dict(status="unresolved", reason="No accepted RED receipt")
            result = prior.get(index, {})
            dispositions.append(dict(task, admission=state, result=result.get("status", "unrun"),
                                     reason=result.get("reason", ""),
                                     cpu_seconds=execution[0]["new_cpu_seconds"] if execution else ""))
        observed, = read(anchor / "anchors.tsv")
        stats = precision(prior, int(spec["total"]), float(observed["observed_statistic"]), int(spec["inherited_slots"]))
        counts = Counter(row["result"] for row in dispositions)
        missing = sum(not row["cpu_seconds"] and row["result"] != "verified"
                      and row["admission"] != "stopped_before_fit" for row in dispositions)
        charge.update(phase=spec["phase"], stage=number, verified=counts["verified"],
                      unresolved=counts["unresolved"], unrun=counts["unrun"], infrastructure_unknown=missing,
                      quality_pass=missing <= max(4, .01*len(tasks)))
        write(stage / "pair_dispositions.tsv", dispositions)
        write(stage / "anchor_results.tsv", [dict(spec, observed_statistic=observed["observed_statistic"], **stats)])
        write(stage / "accounting.tsv", [charge])
        names = ("PLAN.sha256", "submission.tsv", "slurm_accounting.tsv", "pair_dispositions.tsv",
                 "anchor_results.tsv", "accounting.tsv")
        batch.write_seal(sealed, [stage / name for name in names])

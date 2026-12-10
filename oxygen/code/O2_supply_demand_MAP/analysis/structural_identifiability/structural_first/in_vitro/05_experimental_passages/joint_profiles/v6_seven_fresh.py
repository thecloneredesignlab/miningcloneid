"""Freeze, dispatch and collect independent fresh V6 anchor pairs on RED."""

from collections import Counter
import math
import os
from pathlib import Path
import shlex
from shutil import copyfile
import sys

import calibrate_bootstrap as batch
from scan import ARCHIVES, ROOT, digest, read, write
from v6_confirm_endpoints import scheduler
from v6_pair_array import locked, pair_dir
import v6_precision_followup as previous
from v6_precision_pairs import execute, precision
from v6_remaining_runtime import extended_prior
from v6_seven_recovery import validate_result
from v6_target_recovery import accounting

SEALED = ARCHIVES / "20261204_v6_remaining_confirmation_01"
OUT = ARCHIVES / "20261205_v6_seven_confirmation_01"
ROOT_SEED = 2046120501
MAX_FRESH = 4600
MAX_TOTAL = 1599 + MAX_FRESH
MODULE = "v6_seven_confirmation.py"
HISTORICAL = tuple(ARCHIVES / folder for folder in (
    "20261204_v6_endpoint_confirmation_01", "20261204_v6_precision_followup_01",
    "20261204_v6_targeted_confirmation_01", "20261204_v6_closure_confirmation_01",
    "20261204_v6_remaining_confirmation_01",
))
SEED_KEYS = ("seed", "state_sha256")


def stage_dir(number):
    return OUT / "stages" / f"stage_{number:02d}"


def archive_path(relative):
    path = (ARCHIVES / relative).resolve()
    assert path.is_relative_to(ARCHIVES.resolve()) and not path.is_relative_to(OUT.resolve()), relative
    return path


def historical_seed_index(exclude=None):
    """Inspect actual seed manifests, avoiding raw pair and lock subtrees."""
    seen = previous.historical_seed_index()
    for directory in (*HISTORICAL, OUT):
        paths = (*directory.glob("anchors/*/seed_manifest.tsv"),
                 *directory.glob("rounds/*/anchors/*/seed_manifest.tsv"),
                 *directory.glob("stages/*/anchors/*/seed_manifest.tsv"))
        for path in paths:
            if exclude is not None and path.parent.resolve() == exclude.resolve():
                continue
            for slot in read(path):
                for key in SEED_KEYS:
                    seen[key].add(slot[key])
    return seen


def fresh_slots(name, code, first, total):
    assert 1 <= first <= total <= MAX_TOTAL
    for index in range(first, total + 1):
        entropy = [ROOT_SEED, MAX_TOTAL, code, index]
        yield dict(parameter=name, root_seed=ROOT_SEED, batch_size=MAX_TOTAL, anchor_code=code,
                   replicate=index, seed=ROOT_SEED * 1_000_000 + code * 10_000 + index,
                   rng="PCG64 via NumPy SeedSequence", state_sha256=batch.state_hash(entropy))


def apply_recovery(records, stage, source, slots, name, value):
    """Overlay only verified outcomes from the sealed frozen-pair collection."""
    if stage is None:
        return records, []
    stage = Path(stage).resolve()
    assert stage.is_relative_to((OUT / "recovery").resolve())
    seal = stage / "COLLECT.sha256"
    batch.check_seal(seal)
    index = {int(row["replicate"]): row for row in records}
    repairs, evidence = recovery_manifest(stage, source), []
    for summary, row, pair_seal in repairs:
        assert summary["old_status"] == "unresolved"
        assert summary["new_status"] in ("verified", "unresolved")
        if row is None:
            continue
        number = int(row["replicate"])
        old = index[number]
        slot = slots[number - 1]
        assert (int(slot["replicate"]), slot["seed"]) == (number, old["seed"])
        assert (row["parameter"], row["seed"], float(row["fixed_value"])) == (
            name, old["seed"], value)
        assert old["status"] == "unresolved" and row["observations_sha256"] == old["observations_sha256"]
        assert row["status"] == summary["new_status"] == "verified"
        statistic = float(row["statistic"])
        assert math.isfinite(statistic) and statistic >= 0.
        assert row["nested"] == "True"
        assert all(int(row[f"{arm}_qualified_starts"]) >= 2 for arm in batch.ARMS)
        assert float(row["independent_likelihood_error"]) < 2e-7
        assert old.keys() <= row.keys()
        index[number] = {key: row[key] for key in old}
        evidence.append(dict(replicate=number, seed=row["seed"], observations_sha256=row["observations_sha256"],
                             statistic=row["statistic"], recovery_collection_sha256=digest(seal),
                             recovery_pair_seal_sha256=digest(pair_seal)))
    return [index[i] for i in sorted(index)], evidence


def recovery_manifest(stage, source):
    batch.check_seal(stage / "PLAN.sha256")
    charge, = read(stage / "accounting.tsv")
    assert charge["quality_pass"] == "True"
    tasks = read(stage / "task_manifest.tsv")
    rows = read(stage / "recovery_results.tsv")
    by_task = {row["task_id"]: row for row in rows}
    assert len(tasks) == len(rows) == len(by_task) == int(charge["tasks"])
    target = source.parents[1].name, source.name
    indices = set()
    for task in tasks:
        if (task["source_archive"], task["source_anchor"]) != target:
            continue
        summary = by_task[task["task_id"]]
        for key in ("source_archive", "source_anchor", "parameter", "replicate", "seed", "value"):
            assert summary[key] == task[key]
        index = int(task["replicate"])
        assert index not in indices
        indices.add(index)
        if summary["new_status"] != "verified":
            yield summary, None, None
            continue
        folder = pair_dir(stage / source.name, task["parameter"], index)
        seal = folder / "RECEIPT.sha256"
        batch.check_seal(seal)
        execution, = read(folder / "recovery_execution.tsv")
        row, = read(folder / "recovery_pair.tsv")
        assert execution == summary and row["statistic"] == summary["statistic"]
        assert digest(folder / "observations.tsv") == summary["file_sha256"] == task["source_observations_sha256"]
        assert digest(folder / "pair.tsv") == task["source_pair_sha256"]
        assert row["observations_sha256"] == summary["observations_sha256"]
        validate_result(row, read(folder / "nesting_receipts.tsv"))
        yield summary, row, seal
    assert indices, f"No recovery scope for {source.name}"


def preflight(run):
    """Revalidate the preceding sealed run and production data contract."""
    batch.check_seal(SEALED / "FINAL.sha256")
    batch.check_seal(previous.SOURCE / "SHA256SUMS")
    score = run.model.score(run.conf.unmap(run.baseline_x())[0])["loss"]
    baseline, = read(previous.SOURCE / "baseline.tsv")
    assert abs(float(baseline["selected_loss"]) - score) < 1e-7
    assert (run.model.contract, run.model.n, len(run.model.dead), int(run.model.kary.sum())) == (
        "J", 225, 195, 104)
    return dict(archive=SEALED.name, sha256=digest(SEALED / "FINAL.sha256"),
                observed_source_sha256=digest(previous.SOURCE / "SHA256SUMS"))


def freeze(run, spec, stage, index, new_pairs, prior_info=None, *, run_dir=None, anchor=None,
           recovery_stage=None):
    """Bind one registered generator, its inherited slots, and a new frozen block."""
    name, side, value = spec["parameter"], spec["side"], float(spec["value"])
    coord = float(spec["coordinate"])
    assert stage > 0 and 1 <= index <= 9 and 0 < new_pairs <= MAX_FRESH and side in ("Lower", "Upper")
    assert abs(run.conf.target_coordinate(name, value) - coord) < 1e-12
    registered, = (row for row in read(SEALED / "tested_values.tsv")
                   if row["parameter"] == name and abs(float(row["coordinate"]) - coord) < 1e-12)
    assert float(registered["value"]) == value and registered["packet"] == spec["packet"]
    source = archive_path(spec["packet"])
    batch.check_seal(source / "FREEZE.sha256")
    inherited = 199 if prior_info is None else 1599
    if prior_info is not None:
        run_dir = Path(run_dir or source.parents[1]).resolve()
        anchor = anchor or source.name
        assert source == run_dir / "anchors" / anchor
        assert (prior_info["parameter"], prior_info["side"], float(prior_info["value"])) == (name, side, value)
    else:
        assert run_dir is None and anchor is None and recovery_stage is None
    code = stage * 10 + index
    label = f"a{code:02d}_{name}_{side.lower()}"
    dest = OUT / "anchors" / label
    total = inherited + new_pairs
    recovery_sha = digest(Path(recovery_stage) / "COLLECT.sha256") if recovery_stage else ""
    if recovery_stage:
        batch.check_seal(Path(recovery_stage) / "COLLECT.sha256")
    prepared = read(dest / "prepared.tsv")
    if prepared:
        row, = prepared
        assert (row["parameter"], row["side"], float(row["value"]), int(row["total"]),
                int(row["inherited_slots"]), row["recovery_collection_sha256"]) == (
                    name, side, value, total, inherited, recovery_sha)
        batch.check_seal(dest / "FREEZE.sha256")
        assert digest(dest / "FREEZE.sha256") == row["input_sha256"]
        assert digest(source / "FREEZE.sha256") == row["source_sha256"]
        return row

    if prior_info is None:
        observed = source
        frozen = previous.original_slots(source, name)
        records = previous.archive_records(source, name, frozen)
    else:
        observed, frozen, records = extended_prior(source, prior_info, run_dir, anchor, name)
    assert len(frozen) == inherited
    records, repairs = apply_recovery(records, recovery_stage, source, frozen, name, value)
    replay = previous.audit_observed(observed, run, name, value, domain=side if coord in (0., 1.) else "")
    new = list(fresh_slots(name, code, inherited + 1, total))
    slots = [*frozen, *new]
    seen = historical_seed_index(exclude=dest)
    for key in SEED_KEYS:
        assert len({str(row[key]) for row in slots}) == total
        assert all(str(row[key]) not in seen[key] for row in new), key

    dest.mkdir(parents=True, exist_ok=True)
    for file in previous.STATIC_FILES:
        assert digest(source / file) == digest(observed / file)
        copyfile(source / file, dest / file)
    write(dest / "generator_replay.tsv", [replay])
    write(dest / "seed_manifest.tsv", slots)
    write(dest / "prior_pairs.tsv", records)
    write(dest / "prior_failure_count.tsv", [dict(failed=inherited - sum(
        row["status"] == "verified" for row in records))])
    sealed = [*previous.STATIC_FILES, "generator_replay.tsv", "seed_manifest.tsv",
              "prior_pairs.tsv", "prior_failure_count.tsv"]
    if repairs:
        write(dest / "recovery_overlay.tsv", repairs)
        sealed.append("recovery_overlay.tsv")
    batch.write_seal(dest / "FREEZE.sha256", [dest / file for file in sealed])
    result = dict(anchor=label, parameter=name, side=side, value=value, coordinate=coord,
                  packet=str(observed.relative_to(ARCHIVES.resolve())), code=code, stage=stage,
                  inherited_slots=inherited, total=total, input_sha256=digest(dest / "FREEZE.sha256"),
                  source_sha256=digest(source / "FREEZE.sha256"), recovery_collection_sha256=recovery_sha,
                  recovered_inherited=len(repairs))
    write(dest / "prepared.tsv", [result])
    return result


def submit(script, mode, number, slots=0, after=""):
    assert 0 <= slots <= MAX_FRESH
    tag = f"v6-seven-1205-{mode}-{number:02d}"
    assert not scheduler("squeue", "--name", tag, "-h", "-o", "%F")
    root = Path(os.environ["V6_ROOT"])
    command = [sys.executable, "-Bu", str(Path(__file__).with_name(script)), mode, str(number)]
    shell = (f"set -e; export V6_ROOT={shlex.quote(str(root))}; "
             f"source {shlex.quote(str(root / 'ops/runtime.sh'))}; exec {shlex.join(command)}")
    (OUT / "logs").mkdir(parents=True, exist_ok=True)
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


def task_manifest(specs, number):
    spec, = specs
    assert int(spec["stage"]) == number
    anchor = OUT / "anchors" / spec["anchor"]
    batch.check_seal(anchor / "FREEZE.sha256")
    assert digest(anchor / "FREEZE.sha256") == spec["input_sha256"]
    inherited, total = int(spec["inherited_slots"]), int(spec["total"])
    new = read(anchor / "seed_manifest.tsv")[inherited:]
    assert [int(slot["replicate"]) for slot in new] == list(range(inherited + 1, total + 1))
    assert 0 < len(new) <= MAX_FRESH
    seen = historical_seed_index(exclude=anchor)
    tasks = []
    for slot in new:
        assert slot["parameter"] == spec["parameter"] and int(slot["root_seed"]) == ROOT_SEED
        assert batch.state_hash(batch.entropy(slot)) == slot["state_sha256"]
        for key in SEED_KEYS:
            assert slot[key] not in seen[key], (spec["anchor"], key, slot["replicate"])
            seen[key].add(slot[key])
        tasks.append(dict(task_id=len(tasks) + 1, anchor=spec["anchor"], parameter=spec["parameter"],
                          replicate=slot["replicate"], seed=slot["seed"], total=total,
                          seal_sha256=spec["input_sha256"]))
    return tasks


def stage_tasks(specs, number, previous_job="", *, script=MODULE):
    """Submit exactly one array, guarded by immutable plan and durable intents."""
    stage = stage_dir(number)
    stage.mkdir(parents=True, exist_ok=True)
    receipt_file = stage / "submission.tsv"
    array_intent = stage / "submission_intent.tsv"
    controller_intent = stage / "controller_intent.tsv"
    with locked(stage / ".submit.lock"):
        prior = read(receipt_file)
        if prior:
            receipt, = prior
            assert int(receipt["stage"]) == number
            batch.check_seal(stage / "PLAN.sha256")
            assert read(stage / "anchors.tsv") == [{k: str(v) for k, v in row.items()} for row in specs]
        else:
            if array_intent.exists():
                raise RuntimeError("Reconcile the existing array submission intent before dispatch")
            tasks = task_manifest(specs, number)
            write(stage / "anchors.tsv", specs)
            write(stage / "task_manifest.tsv", tasks)
            batch.write_seal(stage / "PLAN.sha256", [stage / "anchors.tsv", stage / "task_manifest.tsv"])
            write(array_intent, [dict(stage=number, tasks=len(tasks), plan_sha256=digest(stage / "PLAN.sha256"),
                                      utc=previous.utc())])
            job = submit(script, "pair", number, slots=len(tasks), after=f"afterok:{previous_job}" if previous_job else "")
            receipt = dict(array=job, controller="", tasks=len(tasks), qos="xxlarge", stage=number,
                           submitted_utc=previous.utc())
            write(receipt_file, [receipt])
        if not receipt["controller"]:
            if controller_intent.exists():
                raise RuntimeError("Reconcile the existing collector submission intent before dispatch")
            write(controller_intent, [dict(stage=number, array=receipt["array"], utc=previous.utc())])
            receipt["controller"] = submit(script, "control", number, after=f'afterany:{receipt["array"]}')
            write(receipt_file, [receipt])
            print(f"Stage {number} submitted {receipt['tasks']} pairs in RED array {receipt['array']}.", flush=True)
    return receipt


def run_pair(number):
    stage = stage_dir(number)
    batch.check_seal(stage / "PLAN.sha256")
    task_id = int(os.environ["SLURM_ARRAY_TASK_ID"])
    tasks = read(stage / "task_manifest.tsv")
    assert 1 <= task_id <= len(tasks)
    task = tasks[task_id - 1]
    assert int(task["task_id"]) == task_id
    execute(OUT / "anchors" / task["anchor"], task)


def collect(number):
    """Account for every planned fresh slot and seal the independent verdicts."""
    stage = stage_dir(number)
    batch.check_seal(stage / "PLAN.sha256")
    ready = stage / "COLLECT.sha256"
    with locked(stage / ".collect.lock"):
        if ready.is_file():
            batch.check_seal(ready)
            charge, = read(stage / "accounting.tsv")
            return dict(charge, quality_pass=charge["quality_pass"] == "True")
        spec, = read(stage / "anchors.tsv")
        job, = read(stage / "submission.tsv")
        tasks = read(stage / "task_manifest.tsv")
        inherited, total = int(spec["inherited_slots"]), int(spec["total"])
        assert len(tasks) == int(job["tasks"]) == total - inherited
        assert [int(task["replicate"]) for task in tasks] == list(range(inherited + 1, total + 1))
        charge = accounting(stage, job["array"], len(tasks))
        anchor = OUT / "anchors" / spec["anchor"]
        batch.check_seal(anchor / "FREEZE.sha256")
        assert digest(anchor / "FREEZE.sha256") == spec["input_sha256"]
        prior_rows = read(anchor / "prior_pairs.tsv")
        records = {int(row["replicate"]): row for row in prior_rows}
        assert len(records) == len(prior_rows) and all(1 <= i <= inherited for i in records)
        observed, = read(anchor / "anchors.tsv")
        ledger = {row["replicate"]: row for row in read(anchor / "admission.tsv")}
        dispositions = []
        for task in tasks:
            index = int(task["replicate"])
            assert (task["anchor"], task["parameter"]) == (spec["anchor"], spec["parameter"])
            folder = pair_dir(anchor, spec["parameter"], index)
            terminal = read(folder / "pair.tsv")
            execution = read(folder / "execution.tsv")
            state = ledger.get(task["replicate"], {}).get("state", "not_admitted")
            if terminal:
                record, = terminal
                batch.pair_receipt(anchor, record)
                assert (record["seed"], int(record["replicate"]), float(record["fixed_value"])) == (
                    task["seed"], index, float(spec["value"]))
                records[index] = record
            elif state in ("admitted", "technical_failure"):
                records[index] = dict(status="unresolved", reason="No accepted RED fit receipt")
            record = records.get(index, {})
            dispositions.append(dict(task, admission=state, result=record.get("status", "unrun"),
                                     reason=record.get("reason", ""),
                                     new_cpu_seconds=execution[0]["new_cpu_seconds"] if execution else ""))
        statistics = precision(records, total, float(observed["observed_statistic"]), inherited)
        write(stage / "pair_dispositions.tsv", dispositions)
        write(stage / "anchor_results.tsv", [dict(spec, observed_statistic=observed["observed_statistic"], **statistics)])
        missing = sum(row["admission"] in ("admitted", "technical_failure", "not_admitted")
                      and not row["new_cpu_seconds"] and row["result"] != "verified" for row in dispositions)
        counts = Counter(row["result"] for row in dispositions)
        assert set(counts) <= {"verified", "unresolved", "unrun"}
        charge.update(stage=number, verified=counts["verified"], unresolved=counts["unresolved"], unrun=counts["unrun"],
                      infrastructure_unknown=missing, quality_pass=missing <= max(4, .01 * len(dispositions)),
                      worker_core_hours=sum(float(row["new_cpu_seconds"] or 0) for row in dispositions) / 3600)
        write(stage / "accounting.tsv", [charge])
        names = ("PLAN.sha256", "submission.tsv", "slurm_accounting.tsv", "pair_dispositions.tsv",
                 "anchor_results.tsv", "accounting.tsv")
        batch.write_seal(ready, [stage / name for name in names])
        print(f"Stage {number}: {charge['verified']} verified, {charge['unresolved']} unresolved, "
              f"{charge['unrun']} unrun.", flush=True)
    return charge

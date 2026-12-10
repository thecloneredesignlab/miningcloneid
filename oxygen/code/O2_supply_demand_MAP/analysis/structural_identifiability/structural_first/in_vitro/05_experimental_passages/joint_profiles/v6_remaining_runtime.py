"""RED execution and archival provenance for the remaining seven V6 directions."""

from collections import defaultdict
import os
from pathlib import Path
import shlex
from shutil import copyfile
import sys

import calibrate_bootstrap as batch
from scan import ARCHIVES, ROOT, digest, read, write
from v6_confirm_endpoints import scheduler
from v6_pair_array import pair_dir
import v6_precision_followup as previous
from v6_precision_pairs import execute, precision
from v6_target_recovery import accounting
from v6_targeted_confirmation import OUT as TARGETED

SEALED = ARCHIVES / "20261204_v6_closure_confirmation_01"
OUT = ARCHIVES / "20261204_v6_remaining_confirmation_01"
ROOT_SEED = 2046120404
MODULE = "v6_remaining_confirmation.py"
STAGE_CAP = {number: 1400 for number in range(1, 12)}
STAGE_CAP.update({1: 4200, 2: 6000, 5: 4600})
EXTENSIONS = {("n_O", "Lower", 2): (SEALED, "a13_n_O_lower", 3200),
              ("mu_hp", "Upper", 5): (TARGETED, "a24_mu_hp_upper", 4600)}


def stage_dir(number):
    return OUT / "stages" / f"stage_{number:02d}"


def archive_path(relative):
    path = (ARCHIVES / relative).resolve()
    assert path.is_relative_to(ARCHIVES.resolve()) and not path.is_relative_to(OUT.resolve())
    return path


def extended_prior(source, info, run_dir, anchor, name):
    batch.check_seal(run_dir / "FINAL.sha256")
    sealed_info, = (row for row in read(run_dir / "precision_audit.tsv") if row["anchor"] == anchor)
    assert sealed_info == info and int(info["pooled_total"]) == 1599 and int(info["inherited_slots"]) == 199
    assert digest(source / "FREEZE.sha256") == info["input_sha256"]
    generator = archive_path(info["packet"])
    batch.check_seal(generator / "FREEZE.sha256")
    assert digest(generator / "FREEZE.sha256") == info["source_sha256"]
    assert all(digest(source / f) == digest(generator / f) for f in previous.STATIC_FILES)
    frozen = read(source / "seed_manifest.tsv")
    assert [int(r["replicate"]) for r in frozen] == list(range(1, 1600))
    old_slots = previous.original_slots(generator, name)
    first_records = previous.archive_records(generator, name, old_slots)
    assert old_slots == frozen[:199] and first_records == read(source / "prior_pairs.tsv")
    records = {int(r["replicate"]): r for r in first_records}
    for slot in frozen[199:]:
        index = int(slot["replicate"])
        assert slot["parameter"] == name
        assert batch.state_hash(batch.entropy(slot)) == slot["state_sha256"]
        terminal = read(pair_dir(source, name, index) / "pair.tsv")
        if terminal:
            record, = terminal
            batch.pair_receipt(source, record)
            assert record["seed"] == slot["seed"] and int(record["replicate"]) == index
            assert float(record["fixed_value"]) == float(info["value"])
            records[index] = record
    observed, = read(generator / "anchors.tsv")
    assert float(observed["observed_statistic"]) == float(info["observed_statistic"])
    check = precision(records, 1599, float(info["observed_statistic"]), 199)
    for group in ("pooled", "fresh"):
        for key in ("total", "verified", "unresolved", "unrun", "exceedances"):
            field = f"{group}_{key}"
            assert check[field] == int(info[field])
    return generator, frozen, [records[i] for i in sorted(records)]


def fresh_slots(name, code, first, total):
    batch_size = 6199
    assert 1 <= first <= total <= batch_size
    for index in range(first, total + 1):
        entropy = [ROOT_SEED, batch_size, code, index]
        yield dict(parameter=name, root_seed=ROOT_SEED, batch_size=batch_size, anchor_code=code,
                   replicate=index, seed=ROOT_SEED * 1_000_000 + code * 10_000 + index,
                   rng="PCG64 via NumPy SeedSequence", state_sha256=batch.state_hash(entropy))


def freeze(run, spec, stage, index, new_pairs, prior_info=None):
    """Replay the observed anchor, then freeze all inherited and newly authorized draws."""
    name, side, value = spec["parameter"], spec["side"], float(spec["value"])
    coord = float(spec["coordinate"])
    assert 1 <= index <= 3 and 0 < new_pairs <= STAGE_CAP[stage] and side in ("Lower", "Upper")
    assert abs(run.conf.target_coordinate(name, value) - coord) < 1e-12
    start, = (row for row in read(SEALED / "tested_values.tsv") if row["parameter"] == name
              and abs(float(row["coordinate"]) - coord) < 1e-12)
    assert (float(start["value"]), start["packet"], start["decision"]) == (value, spec["packet"], "Inconclusive")
    source = archive_path(spec["packet"])
    batch.check_seal(source / "FREEZE.sha256")
    inherited = 1599 if prior_info is not None else 199
    if prior_info is not None:
        run_dir, anchor, cap = EXTENSIONS[(name, side, stage)]
        assert source == (run_dir / "anchors" / anchor).resolve() and new_pairs <= cap
        assert (prior_info["parameter"], prior_info["side"], float(prior_info["value"])) == (name, side, value)
    else:
        assert new_pairs <= 1400
    code = stage * 10 + index
    label = f"a{code:02d}_{name}_{side.lower()}"
    dest = OUT / "anchors" / label
    dest.mkdir(parents=True, exist_ok=True)
    total = inherited + new_pairs
    prepared = read(dest / "prepared.tsv")
    if prepared:
        row, = prepared
        assert (row["parameter"], row["side"], float(row["value"]), int(row["total"]),
                int(row["inherited_slots"])) == (name, side, value, total, inherited)
        batch.check_seal(dest / "FREEZE.sha256")
        assert digest(dest / "FREEZE.sha256") == row["input_sha256"]
        assert digest(source / "FREEZE.sha256") == row["source_sha256"]
        return row
    if prior_info is not None:
        observed, frozen, records = extended_prior(source, prior_info, run_dir, anchor, name)
    else:
        observed = source
        frozen = previous.original_slots(source, name)
        records = previous.archive_records(source, name, frozen)
    assert len(frozen) == inherited
    replay = previous.audit_observed(observed, run, name, value)
    for file in previous.STATIC_FILES:
        copyfile(source / file, dest / file)
    slots = [*frozen, *fresh_slots(name, code, inherited + 1, total)]
    for key in ("seed", "state_sha256"):
        assert len({str(r[key]) for r in slots}) == total
    write(dest / "generator_replay.tsv", [replay])
    write(dest / "seed_manifest.tsv", slots)
    write(dest / "prior_pairs.tsv", records)
    write(dest / "prior_failure_count.tsv", [dict(failed=inherited - sum(
        r["status"] == "verified" for r in records))])
    sealed_names = (*previous.STATIC_FILES, "generator_replay.tsv", "seed_manifest.tsv",
                    "prior_pairs.tsv", "prior_failure_count.tsv")
    batch.write_seal(dest / "FREEZE.sha256", [dest / file for file in sealed_names])
    row = dict(anchor=label, parameter=name, side=side, value=value, coordinate=coord,
               packet=str(observed.relative_to(ARCHIVES.resolve())), code=code, stage=stage,
               inherited_slots=inherited, total=total, input_sha256=digest(dest / "FREEZE.sha256"),
               source_sha256=digest(source / "FREEZE.sha256"))
    write(dest / "prepared.tsv", [row])
    return row


def submit(script, mode, number, slots=0, after=""):
    tag = f"v6-last-1204-{mode}-{number:02d}"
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
    seen = previous.historical_seed_index()
    selected = {row["anchor"] for row in specs}
    assert len(selected) == len(specs) and len({(row["parameter"], row["side"]) for row in specs}) == len(specs)
    for directory in (previous.OUT, TARGETED, SEALED, OUT):
        for path in directory.glob("anchors/*/seed_manifest.tsv"):
            if directory == OUT and path.parent.name in selected:
                continue
            for seed in read(path):
                for key, pool in seen.items():
                    pool.add(seed[key])
    tasks = []
    for spec in specs:
        assert int(spec["stage"]) == number
        anchor = OUT / "anchors" / spec["anchor"]
        batch.check_seal(anchor / "FREEZE.sha256")
        assert digest(anchor / "FREEZE.sha256") == spec["input_sha256"]
        inherited, total = int(spec["inherited_slots"]), int(spec["total"])
        new = read(anchor / "seed_manifest.tsv")[inherited:]
        assert [int(slot["replicate"]) for slot in new] == list(range(inherited + 1, total + 1))
        for slot in new:
            for key, pool in seen.items():
                assert slot[key] not in pool, (spec["anchor"], key, slot["replicate"])
                pool.add(slot[key])
            tasks.append(dict(task_id=len(tasks) + 1, anchor=spec["anchor"], parameter=spec["parameter"],
                              replicate=slot["replicate"], seed=slot["seed"], total=total,
                              seal_sha256=spec["input_sha256"]))
    assert 0 < len(tasks) <= STAGE_CAP[number]
    return tasks


def stage_tasks(specs, number, previous_job=""):
    """Submit a single immutable array; interrupted submissions require reconciliation."""
    stage = stage_dir(number)
    stage.mkdir(parents=True, exist_ok=True)
    receipt_file = stage / "submission.tsv"
    array_intent = stage / "submission_intent.tsv"
    controller_intent = stage / "controller_intent.tsv"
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
        job = submit(MODULE, "pair", number, slots=len(tasks), after=f"afterok:{previous_job}" if previous_job else "")
        receipt = dict(array=job, controller="", tasks=len(tasks), qos="xxlarge", stage=number,
                       submitted_utc=previous.utc())
        write(receipt_file, [receipt])
    if not receipt["controller"]:
        if controller_intent.exists():
            raise RuntimeError("Reconcile the existing collector submission intent before dispatch")
        write(controller_intent, [dict(stage=number, array=receipt["array"], utc=previous.utc())])
        receipt["controller"] = submit(MODULE, "control", number, after=f'afterany:{receipt["array"]}')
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
    stage = stage_dir(number)
    batch.check_seal(stage / "PLAN.sha256")
    ready = stage / "COLLECT.sha256"
    if ready.is_file():
        batch.check_seal(ready)
        charge, = read(stage / "accounting.tsv")
        return dict(charge, quality_pass=charge["quality_pass"] == "True")
    job, = read(stage / "submission.tsv")
    charge = accounting(stage, job["array"], int(job["tasks"]))
    by_anchor = defaultdict(list)
    for task in read(stage / "task_manifest.tsv"):
        by_anchor[task["anchor"]].append(task)
    dispositions, results = [], []
    for spec in read(stage / "anchors.tsv"):
        anchor = OUT / "anchors" / spec["anchor"]
        batch.check_seal(anchor / "FREEZE.sha256")
        assert digest(anchor / "FREEZE.sha256") == spec["input_sha256"]
        prior = {int(r["replicate"]): r for r in read(anchor / "prior_pairs.tsv")}
        observed, = read(anchor / "anchors.tsv")
        ledger = {r["replicate"]: r for r in read(anchor / "admission.tsv")}
        for task in by_anchor[spec["anchor"]]:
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
                prior[index] = dict(status="unresolved", reason="No accepted RED fit receipt")
            record = prior.get(index, {})
            dispositions.append(dict(task, admission=state, result=record.get("status", "unrun"),
                                     reason=record.get("reason", ""),
                                     new_cpu_seconds=execution[0]["new_cpu_seconds"] if execution else ""))
        stats = precision(prior, int(spec["total"]), float(observed["observed_statistic"]),
                          int(spec["inherited_slots"]))
        results.append(dict(spec, observed_statistic=observed["observed_statistic"], **stats))
    assert len(dispositions) == int(job["tasks"])
    write(stage / "pair_dispositions.tsv", dispositions)
    write(stage / "anchor_results.tsv", results)
    missing = sum(r["admission"] in ("admitted", "technical_failure", "not_admitted")
                  and not r["new_cpu_seconds"] and r["result"] != "verified" for r in dispositions)
    charge.update(stage=number, verified=sum(r["result"] == "verified" for r in dispositions),
                  unresolved=sum(r["result"] == "unresolved" for r in dispositions),
                  unrun=sum(r["result"] == "unrun" for r in dispositions), infrastructure_unknown=missing,
                  quality_pass=missing <= max(4, .01 * len(dispositions)),
                  worker_core_hours=sum(float(r["new_cpu_seconds"] or 0) for r in dispositions) / 3600)
    write(stage / "accounting.tsv", [charge])
    names = ("PLAN.sha256", "submission.tsv", "slurm_accounting.tsv", "pair_dispositions.tsv",
             "anchor_results.tsv", "accounting.tsv")
    batch.write_seal(ready, [stage / name for name in names])
    print(f"Stage {number}: {charge['verified']} verified, {charge['unresolved']} unresolved, "
          f"{charge['unrun']} unrun.", flush=True)
    return charge

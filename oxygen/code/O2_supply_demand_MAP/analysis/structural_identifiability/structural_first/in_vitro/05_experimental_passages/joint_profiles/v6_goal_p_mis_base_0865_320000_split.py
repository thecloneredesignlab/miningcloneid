"""One fixed V6 .865 confirmation cohort, dispatched as four RED arrays."""

import argparse
from collections import Counter
from contextlib import contextmanager
from datetime import datetime, timezone
import csv
import fcntl
from hashlib import sha256
from itertools import chain
from math import isfinite
import os
from pathlib import Path
import re
from shutil import copyfile
import subprocess
from zoneinfo import ZoneInfo

NAME = "20261206_v6_goal_p_mis_base_0865_320000_01"
PARAMETER = "p_mis_base"
COORDINATE = .865
VALUE = .001583467134159394
STATISTIC = .5818148742750964
FRESH = 320000
PRIOR = 48000
PRIOR_K = 2455
PRIOR_U = 185
SEED_BLOCK = 400000
STAGE = 1
CHUNK = 80000
CHECKPOINT = 8000
STEM = "v6-goal-pmis0865-320k"
RUNTIME_SHA = "c0df90c1f65d4b5ad61880c48482190c9d201154b5be54335d29052c29ac8d11"
OLD_PLAN = "f0ff115fff7d04b7c830f36fb8c2db18e08d816797238d6ebd6b5a45cddd18f4"
OLD_COLLECT = "31322133b4fe14acc331abdb7a1f2665346e4ec48f21695d891811aa06cc820a"
OLD_OBSERVED = "f2070eb02667c4d468bd754b8fc14d1219fba8219a68b4c874f172a9960d4fe1"
OLD_MEASURED_COLLECT = "b1d0e7ca2e2c50c89b537ac333d21fa0420133c85da2d5c21f44285cb4a8aab8"
SLURM = Path("/cm/shared/apps/slurm/current/bin")
TERMINAL = {
    "COMPLETED", "FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY",
    "NODE_FAIL", "BOOT_FAIL", "PREEMPTED", "DEADLINE", "REVOKED", "SPECIAL_EXIT",
}
DISPOSITIONS = (
    "task_id", "replicate", "seed", "array_id", "local_task", "result",
    "reason", "per_task_cpu_seconds", "receipt_sha256",
)


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def rows(path):
    with Path(path).open(newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def one(path):
    value, = rows(path)
    return value


def put(path, fields, values):
    path = Path(path)
    pending = path.with_suffix(path.suffix + ".tmp")
    with pending.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(values)
    pending.replace(path)


def put_one(path, row):
    put(path, tuple(row), (row,))


def seal(folder, target, members):
    path = folder / target
    pending = path.with_suffix(path.suffix + ".tmp")
    pending.write_text("".join(f"{digest(folder / name)}  {name}\n" for name in sorted(members)))
    pending.replace(path)


def sealed_entries(path, expected_members=None, verify=True):
    entries = {}
    for line in path.read_text().splitlines():
        checksum, name = line.split("  ", 1)
        require(bool(re.fullmatch(r"[0-9a-f]{64}", checksum))
                and not Path(name).is_absolute() and ".." not in Path(name).parts
                and name not in entries, f"Invalid seal entry in {path}")
        entries[name] = checksum
    if expected_members is not None:
        require(set(entries) == set(expected_members), f"Unexpected seal members in {path}")
    if verify:
        for name, checksum in entries.items():
            require(digest(path.parent / name) == checksum, f"Receipt changed: {path.parent / name}")
    return entries


@contextmanager
def locked(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a") as stream:
        fcntl.flock(stream, fcntl.LOCK_EX)
        yield


def ranges():
    return [
        dict(chunk=i + 1, offset=i * CHUNK, local_first=1, local_last=CHUNK,
             global_first=i * CHUNK + 1, global_last=(i + 1) * CHUNK,
             job_name=f"{STEM}-{i + 1}")
        for i in range(4)
    ]


def binding(path):
    records = list(rows(path))
    expected = ranges()
    require(len(records) == len(expected), "Partial or duplicate array binding")
    ids = set()
    for row, spec in zip(records, expected):
        require(all(row[key] == str(value) for key, value in spec.items()),
                "Array offset or assigned range changed")
        require(row["array_id"].isdigit() and row["array_id"] not in ids,
                "Array job ID is invalid or repeated")
        ids.add(row["array_id"])
    return records


def dependency(records):
    return "afterany:" + ":".join(row["array_id"] for row in records)


def map_task(records, array, local):
    matched = [row for row in records if row["array_id"] == array]
    require(len(matched) == 1 and 1 <= local <= CHUNK, "Unregistered array or local task")
    row, = matched
    logical = int(row["offset"]) + local
    require(int(row["global_first"]) <= logical <= int(row["global_last"]), "Task outside its range")
    return logical


def slot_line(index, slot):
    return (f'{index:06d}\t{int(slot["replicate"]):06d}\t{slot["seed"]}\t'
            f'{slot["state_sha256"]}\n').encode()


def runtime():
    import v6_postv7_runtime as worker

    require(digest(Path(worker.__file__)) == RUNTIME_SHA, "Wrong pinned runtime")
    worker.SEED_BLOCK = SEED_BLOCK
    worker.slot_line = slot_line
    return worker


def old_archive(worker):
    """Read the untouched formal packets. Never consume retrospective diagnostics."""
    from v6_goal_p_mis_base_0865_48000 import OUT as old_out, verify as verify_old
    from v6_precision_followup import STATIC_FILES

    root = worker.ARCHIVES
    old = old_out / "stages/stage_01"
    measured = root / "20261206_v6_goal_p_mis_base_0845_0865_observed_01/observed"
    native = measured / "02_p_mis_base"
    for path, expected in (
        (old / "PLAN.sha256", OLD_PLAN), (old / "COLLECT.sha256", OLD_COLLECT),
        (measured / "COLLECT.sha256", OLD_MEASURED_COLLECT), (native / "FREEZE.sha256", OLD_OBSERVED),
    ):
        require(digest(path) == expected, f"Wrong historical source: {path}")
        sealed_entries(path)
    sealed_entries(native / "COMPLETE.sha256")
    require(all(digest(native / name) == digest(old / "anchor" / name) for name in STATIC_FILES),
            "Historical generator differs from the observed packet")
    prior_status = one(native / "observed_status.tsv")
    require(prior_status["status"] == "Verified" and int(prior_status["qualifying_starts"]) == 3
            and float(prior_status["observed_statistic"]) == STATISTIC,
            "Historical observed statistic or fit quality changed")
    a = one(old / "anchor_results.tsv")
    require((a["phase"], a["quality_pass"], a["endpoint_eligible"]) == ("Confirmation", "True", "True")
            and (float(a["coordinate"]), float(a["value"]), float(a["observed_statistic"]))
                == (COORDINATE, VALUE, STATISTIC)
            and tuple(int(a[k]) for k in ("fresh_total", "fresh_exceedances", "fresh_unresolved", "fresh_unrun"))
                == (PRIOR, PRIOR_K, PRIOR_U, 0), "Wrong raw historical cohort")
    original_formatter = worker.slot_line
    worker.SEED_BLOCK = 60000
    worker.slot_line = lambda i, r: (
        f'{i:05d}\t{int(r["replicate"]):05d}\t{r["seed"]}\t{r["state_sha256"]}\n').encode()
    slots, members = [], []
    try:
        spec = verify_old(old)
        for i, item in enumerate(rows(old / "pair_dispositions.tsv"), 1):
            slot = worker.read_index(old / "indexed_seed_manifest.tsv", spec, i)
            require(int(item["task_id"]) == int(item["replicate"]) == i
                    and item["seed"] == slot["seed"], "Historical task identity changed")
            bucket, packet = worker.pair_location(old, spec, i)
            source_seal = packet / "PAIR.sha256"
            require(digest(source_seal) == item["receipt_sha256"], "Historical pair seal changed")
            sealed_entries(source_seal)
            saved = worker.completed(bucket, packet, spec, slot)
            require(saved["status"] == item["result"], "Historical disposition changed")
            slots.append(slot)
            members.append(dict(replicate=i, seed=slot["seed"], status=saved["status"],
                                statistic=saved["statistic"], receipt_sha256=item["receipt_sha256"]))
    finally:
        worker.SEED_BLOCK = SEED_BLOCK
        worker.slot_line = original_formatter
    require(len(slots) == PRIOR and all(len({r[k] for r in slots}) == PRIOR for k in ("seed", "state_sha256")),
            "Historical seed or state duplication")
    require(sum(is_exceed(row) for row in members) == PRIOR_K
            and sum(row["status"] == "unresolved" for row in members) == PRIOR_U,
            "Historical raw counts changed")
    return native, STATIC_FILES, slots, members


def is_exceed(row):
    if row["status"] != "verified":
        return False
    statistic = float(row["statistic"])
    require(isfinite(statistic) and statistic >= 0, "Invalid verified statistic")
    return statistic >= STATISTIC


def approval(approval_path, expected):
    require(approval_path.name == "APPROVAL.sha256" and digest(approval_path) == expected,
            "Exact prospective approval digest required")
    entries = sealed_entries(approval_path)
    spec = one(approval_path.parent / "release.tsv")
    require(spec.get("science_evidence_sha256") in {v for k, v in entries.items() if k != "release.tsv"},
            "Approval omitted scientific evidence")
    expected_scope = dict(
        phase="Confirmation", stage="1", parameter=PARAMETER, side="Lower", coordinate="0.865",
        target="Retained", new_pairs=str(FRESH), inherited=str(PRIOR), screening_pairs="0",
        prior_collect_sha256=OLD_COLLECT, adapter_sha256=digest(Path(__file__)),
    )
    require(all(spec.get(k) == v for k, v in expected_scope.items()), "Approval scope changed")
    require(all(spec.get(k) == "True" for k in
                ("scientific_pass", "independent_pass", "technical_pass", "release")),
            "Approval gates incomplete")
    require(bool(re.fullmatch(r"[1-9][0-9]{9}", spec["root_seed"])),
            "Prospectively registered root seed required")
    return spec, entries


def prepare(root, approved, exact_digest):
    """Production-only freeze. Do not call as a dry run."""
    from v6_goal_p_mis_base_0845_96000 import register_indexed

    worker = runtime()
    folder = worker.stage_dir(STAGE, root)
    spec, sources = approval(approved, exact_digest)
    with locked(worker.ARCHIVES / ".v6_split_seed_registry.lock"), locked(folder / ".prepare.lock"):
        require(not (folder / "PLAN.sha256").exists() and not (folder / "indexed_seed_manifest.tsv").exists(),
                "Reconcile existing PLAN or partial registration")
        native, static, slots, prior = old_archive(worker)
        used, count = worker.scan_history()
        indexed = register_indexed(root, used)
        for member in slots:
            for field in ("seed", "state_sha256"):
                used[field].add(member[field])
        for name in static:
            destination = folder / "anchor" / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            copyfile(native / name, destination)
        seal(folder / "anchor", "FREEZE.sha256", static)
        contract = dict(
            stage=STAGE, phase="Confirmation", parameter=PARAMETER, side="Lower", coordinate=COORDINATE,
            value=VALUE, target="Retained", inherited=PRIOR, fresh=FRESH, total=FRESH + PRIOR,
            root_seed=spec["root_seed"], seed_block=SEED_BLOCK, observed_statistic=STATISTIC,
            runtime_sha256=RUNTIME_SHA, adapter_sha256=digest(Path(__file__)),
            approval_sha256=exact_digest, history_manifests=count, indexed_history_manifests=indexed,
            pilot_draws_inherited=0, registered_utc=datetime.now(timezone.utc).replace(microsecond=0).isoformat(),
        )
        folder.joinpath("approval").mkdir(exist_ok=True)
        for name in (*sources, "APPROVAL.sha256"):
            (folder / "approval" / name).parent.mkdir(parents=True, exist_ok=True)
            copyfile(approved.parent / name, folder / "approval" / name)
        put_one(folder / "release_row.tsv", spec)
        put(folder / "ranges.tsv", tuple(ranges()[0]), ranges())
        put(folder / "submission_intent.tsv", ("role", "job_name", "qos", "time_limit", "cpus", "tasks", "dependency"), (
            *(dict(role="array", job_name=row["job_name"], qos="xlarge", time_limit="04:00:00",
                   cpus=1, tasks=CHUNK, dependency="") for row in ranges()),
            dict(role="collector", job_name=f"{STEM}-collect", qos="xlarge", time_limit="04:00:00",
                 cpus=1, tasks=1, dependency="afterany of all four bound arrays"),
        ))
        put(folder / "prior_seed_manifest.tsv", tuple(slots[0]), slots)
        put(folder / "prior_pairs.tsv", tuple(prior[0]), prior)
        put_one(folder / "source_audit.tsv", dict(
            old_plan_sha256=OLD_PLAN, old_collect_sha256=OLD_COLLECT, observed_freeze_sha256=OLD_OBSERVED,
            original_prior_total=PRIOR, original_prior_exceeds=PRIOR_K, original_prior_unknown=PRIOR_U,
            diagnostic_overlay_inherited=False,
        ))
        contract["slot_width"] = worker.write_index(folder / "indexed_seed_manifest.tsv", contract, used)
        require(int(contract["slot_width"]) == 97, "Unexpected fixed-width row")
        put_one(folder / "plan.tsv", contract)
        seal(folder, "PLAN.sha256", ("plan.tsv", "release_row.tsv", "ranges.tsv", "prior_seed_manifest.tsv",
                                    "prior_pairs.tsv", "source_audit.tsv", "indexed_seed_manifest.tsv",
                                    "submission_intent.tsv", "anchor/FREEZE.sha256", "approval/APPROVAL.sha256"))


BIND_MEMBERS = ("PLAN.sha256", "submission.tsv", "collector_submission.tsv", "held_jobs.tsv")


def check_held(folder, records, collector):
    held = list(rows(folder / "held_jobs.tsv"))
    require(len(held) == 5, "Incomplete held-job verification")
    expect = {r["array_id"]: r["job_name"] for r in records}
    require(collector["collector"] not in expect, "Collector ID duplicates an array")
    expect[collector["collector"]] = f"{STEM}-collect"
    require({r["job_id"] for r in held} == set(expect), "Wrong held-job IDs")
    registered = datetime.fromisoformat(one(folder / "plan.tsv")["registered_utc"])
    for row in held:
        require(datetime.fromisoformat(row["submitted_utc"]) >= registered, "Stale allocated job")
        require(row["job_name"] == expect[row["job_id"]] and row["state"] == "PENDING"
                and row["reason"] in (("JobHeldUser", "Dependency") if row["job_id"] == collector["collector"] else ("JobHeldUser",))
                and row["priority"] == "0"
                and row["qos"] == "xlarge" and row["partition"] == "red"
                and row["account"] == "tao.li2" and int(row["cpu_per_task"]) == 1
                and int(row["tasks"]) == int(row["allocated_cpus"]) == 1
                and row["time_limit"] == "04:00:00", "Held job differs from the requested policy")
        array = row["job_id"] != collector["collector"]
        require(row["task_range"] == ("1-80000" if array else "")
                and row["dependency"] == ("" if array else dependency(records)), "Held range or dependency changed")


def live_held(records, collector):
    """Get actual compact Slurm state before sealing the immutable hand-off."""
    ids = [r["array_id"] for r in records] + [collector["collector"]]
    for job_id in ids:
        text = subprocess.check_output([str(SLURM / "scontrol"), "show", "job", "-o", job_id], text=True)
        require(len(text.splitlines()) == 1, "Expected one compact held job row")
        fields = dict(re.findall(r"(?:^|\s)([A-Za-z0-9_/]+)=([^\s]+)", text))
        require(fields.get("JobId") == job_id and fields.get("UserId", "").startswith("4482173("),
                "Held job is not the submitted user job")
        native_dep = fields.get("Dependency", "")
        normalized_dep = ("" if native_dep in ("", "(null)", "None") else
                          re.sub(r"\((?:unfulfilled|fulfilled)\)", "", native_dep))
        submitted = datetime.fromisoformat(fields["SubmitTime"]).replace(tzinfo=ZoneInfo("America/New_York"))
        yield dict(job_id=job_id, job_name=fields["JobName"], state=fields["JobState"], reason=fields["Reason"],
                   submitted_utc=submitted.astimezone(timezone.utc).isoformat(),
                   priority=fields["Priority"], qos=fields["QOS"], partition=fields["Partition"],
                   account=fields["Account"], cpu_per_task=fields["CPUs/Task"], tasks=fields["NumTasks"],
                   allocated_cpus=fields["NumCPUs"], time_limit=fields["TimeLimit"],
                   task_range=fields.get("ArrayTaskId", ""), dependency=normalized_dep)


def verify_binding(folder, verify_plan=False):
    named = sealed_entries(folder / "BIND.sha256", BIND_MEMBERS)
    require(named["PLAN.sha256"] == digest(folder / "PLAN.sha256"), "Stale PLAN binding")
    if verify_plan:
        sealed_entries(folder / "PLAN.sha256")
    records = binding(folder / "submission.tsv")
    collector = one(folder / "collector_submission.tsv")
    require(collector["collector"].isdigit() and collector["dependency"] == dependency(records),
            "Unexpected collector dependency")
    check_held(folder, records, collector)
    return records, collector


def run_worker(root):
    worker = runtime()
    folder = worker.stage_dir(STAGE, root)
    spec = worker.verify_controls(folder)
    require(spec["adapter_sha256"] == digest(Path(__file__)), "Wrong adapter")
    require(all(os.environ.get(key) == "1" for key in
                ("SLURM_CPUS_PER_TASK", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                 "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")), "Wrong CPU or thread count")
    records, _ = verify_binding(folder)
    array, local = os.environ["SLURM_ARRAY_JOB_ID"], int(os.environ["SLURM_ARRAY_TASK_ID"])
    logical = map_task(records, array, local)
    slot = worker.read_index(folder / "indexed_seed_manifest.tsv", spec, logical)
    _, destination = worker.pair_location(folder, spec, logical)
    route = dict(array_id=array, local_task=str(local), task_id=str(logical),
                 replicate=slot["replicate"], seed=slot["seed"], scheduler_job_id=os.environ["SLURM_JOB_ID"])
    with locked(destination / ".route.lock"):
        previous = destination / "task_route.tsv"
        if previous.is_file():
            require(one(previous) == route, "Duplicate task with a new scheduler identity")
        else:
            require(not (destination / "PAIR.sha256").exists(), "Physical packet has no bound scheduler identity")
            put_one(previous, route)
        os.environ["V6_ORIGINAL_ARRAY_TASK_ID"] = str(local)
        os.environ["SLURM_ARRAY_TASK_ID"] = str(logical)
        try:
            worker.run_pair(STAGE, root)
        finally:
            os.environ["SLURM_ARRAY_TASK_ID"] = str(local)


def parse_accounting(raw_lines, array, count=CHUNK):
    """Keep one terminal scheduler row per local slot; do not charge batch steps twice."""
    data = {}
    pattern = re.compile(re.escape(array) + r"_([0-9]+)")
    for line in raw_lines:
        job, state, exit_status, seconds, cpu, workers = line.rstrip("\n").split("|")
        match = pattern.fullmatch(job)
        if match:
            local = int(match[1])
            require(1 <= local <= count and local not in data, "Duplicate or out-of-range Slurm slot")
            status = state.split()[0].rstrip("+")
            require(status in TERMINAL and workers == "1", "Array not fully terminal and single-core")
            data[local] = dict(array_id=array, local_task=local, job_id=job, state=state,
                               exit_code=exit_status, elapsed_seconds=seconds, total_cpu=cpu, allocated_cpus=workers)
    require(set(data) == set(range(1, count + 1)), "Skipped scheduler-local slots")
    return (data[i] for i in range(1, count + 1))


def collect_accounting(folder, work, records):
    for row in records:
        array = row["array_id"]
        target = work / f"accounting_{array}.tsv"
        signature = target.with_suffix(".sha256")
        if signature.is_file():
            sealed_entries(signature, (target.name,))
            continue
        text = subprocess.check_output(
            [str(SLURM / "sacct"), "-n", "-P", "-j", array,
             "-o", "JobID%40,State%40,ExitCode,ElapsedRaw,TotalCPU,AllocCPUS"], text=True)
        put(target, ("array_id", "local_task", "job_id", "state", "exit_code", "elapsed_seconds",
                     "total_cpu", "allocated_cpus"), parse_accounting(text.splitlines(), array, int(row["local_last"])))
        seal(work, signature.name, (target.name,))
    sources = [work / f'accounting_{r["array_id"]}.tsv' for r in records]
    snapshot = folder / "slurm_accounting.tsv"
    header = tuple(next(rows(sources[0])))
    put(snapshot, header, chain.from_iterable(rows(path) for path in sources))
    return snapshot


def verified_checkpoints(work, binding_sha, accounting_sha, resolver):
    """Persist only row-level receipts; aggregate and interpret after all checkpoints exist."""
    for first in range(1, FRESH + 1, CHECKPOINT):
        last = min(first + CHECKPOINT - 1, FRESH)
        name = f"tasks_{first:06d}_{last:06d}"
        data, provenance = f"{name}.tsv", f"{name}_sources.tsv"
        signature = work / f"{name}.sha256"
        identity = dict(first=str(first), last=str(last), binding_sha256=binding_sha,
                        terminal_accounting_sha256=accounting_sha)
        if signature.is_file():
            sealed_entries(signature, (data, provenance))
            require(one(work / provenance) == identity, "Checkpoint belongs to a different terminal snapshot")
        else:
            put(work / data, (*DISPOSITIONS, "statistic"), (resolver(i) for i in range(first, last + 1)))
            put_one(work / provenance, identity)
            seal(work, signature.name, (data, provenance))
        yield work / data


def slot_receipt(worker, folder, spec, records, i):
    slot = worker.read_index(folder / "indexed_seed_manifest.tsv", spec, i)
    chunk = (i - 1) // CHUNK
    array = records[chunk]["array_id"]
    local = i - chunk * CHUNK
    bucket, packet = worker.pair_location(folder, spec, i)
    signature = packet / "PAIR.sha256"
    result = dict(task_id=i, replicate=slot["replicate"], seed=slot["seed"], array_id=array,
                  local_task=local, result="unrun", reason="Missing worker start",
                  per_task_cpu_seconds="", receipt_sha256="", statistic="")
    if signature.is_file():
        names = sealed_entries(signature)
        require("task_route.tsv" in names, "Missing sealed task route")
        route = one(packet / "task_route.tsv")
        require(all(route[k] == str(result[k]) for k in ("task_id", "replicate", "seed", "array_id", "local_task")),
                "Wrong scheduler-to-physical binding")
        row = worker.completed(bucket, packet, spec, slot)
        result.update(result=row["status"], reason=row["reason"], statistic=row["statistic"],
                      receipt_sha256=digest(signature), per_task_cpu_seconds=one(packet / "execution.tsv")["cpu_seconds"])
    elif (packet / "attempt_started.tsv").is_file():
        result.update(result="unresolved", reason="Missing terminal scientific receipt")
    return result


def counts_from_rows(source, count):
    counts = Counter()
    for index, row in enumerate(source, 1):
        require(int(row["task_id"]) == index, "Skipped or duplicate global task")
        status = row["result"]
        require(status in ("verified", "unresolved", "unrun"), "Unknown scientific row status")
        counts[status] += 1
        counts["infrastructure_unknown"] += not row["receipt_sha256"]
        counts["exceedance"] += is_exceed(dict(status=status, statistic=row["statistic"]))
    require(sum(counts[k] for k in ("verified", "unresolved", "unrun")) == count,
            "Incomplete scientific denominator")
    return counts


def collect(root):
    from v6_precision_pairs import bounds, decision
    from v6_target_recovery import slurm_cpu

    worker = runtime()
    folder = worker.stage_dir(STAGE, root)
    with locked(folder / ".collect.lock"):
        sc = folder / "COLLECT.sha256"
        if sc.exists():
            sealed_entries(sc)
            return
        records, collector = verify_binding(folder, verify_plan=True)
        require(os.environ.get("SLURM_JOB_ID") == collector["collector"],
                "Unregistered collector; resume only the same collector job")
        spec = worker.verify_controls(folder)
        require(spec["adapter_sha256"] == digest(Path(__file__)), "Wrong collector adapter")
        work = folder / ".collector_work"
        work.mkdir(mode=0o700, exist_ok=True)
        snapshot = collect_accounting(folder, work, records)
        pieces = list(verified_checkpoints(
            work, digest(folder / "BIND.sha256"), digest(snapshot),
            lambda i: slot_receipt(worker, folder, spec, records, i)))
        scientific = counts_from_rows(chain.from_iterable(rows(p) for p in pieces), FRESH)
        prior = list(rows(folder / "prior_pairs.tsv"))
        require(len(prior) == PRIOR and sum(is_exceed(r) for r in prior) == PRIOR_K
                and sum(r["status"] == "unresolved" for r in prior) == PRIOR_U,
                "Historical counts changed")
        scheduler = Counter()
        for r in rows(snapshot):
            scheduler["tasks"] += 1
            scheduler["cpu_seconds"] += slurm_cpu(r["total_cpu"])
            scheduler["nonzero"] += r["state"] != "COMPLETED" or r["exit_code"] != "0:0"
        require(scheduler["tasks"] == FRESH, "Incomplete Slurm accounting")
        eligible = max(scheduler["nonzero"], scientific["infrastructure_unknown"]) <= max(4, .01 * FRESH)
        fresh_k = scientific["exceedance"]
        fresh_unknown = scientific["unresolved"] + scientific["unrun"]
        fresh = bounds(FRESH, fresh_k, fresh_unknown, .025)
        pooled = bounds(FRESH+PRIOR, fresh_k+PRIOR_K, fresh_unknown+PRIOR_U, .05)
        fresh_decision, pooled_decision = decision(fresh), decision(pooled)
        put(folder / "pair_dispositions.tsv", DISPOSITIONS, (
            {k: row[k] for k in DISPOSITIONS} for row in chain.from_iterable(rows(p) for p in pieces)))
        put_one(folder / "accounting.tsv", dict(
            array=",".join(row["array_id"] for row in records), tasks=FRESH,
            red_tasks=FRESH, red_task_nonzero_exits=scheduler["nonzero"],
            red_core_hours=scheduler["cpu_seconds"] / 3600, quality_pass=eligible, **scientific,
        ))
        put_one(folder / "anchor_results.tsv", dict(
            **spec, fresh_total=FRESH, pooled_total=FRESH+PRIOR, fresh_exceedances=fresh_k,
            fresh_unresolved=scientific["unresolved"], fresh_unrun=scientific["unrun"],
            pooled_exceedances=fresh_k+PRIOR_K, pooled_unresolved=scientific["unresolved"]+PRIOR_U,
            pooled_unrun=scientific["unrun"], fresh_verified=scientific["verified"],
            pooled_verified=scientific["verified"]+PRIOR-PRIOR_U, quality_pass=eligible,
            fresh_confidence=.975, pooled_confidence=.95,
            fresh_bernoulli_se_at_cutoff=(.05*.95/FRESH)**.5,
            pooled_bernoulli_se_at_cutoff=(.05*.95/(FRESH+PRIOR))**.5,
            fresh_decision=fresh_decision, pooled_decision=pooled_decision,
            endpoint_eligible=eligible,
            numerical_decision=fresh_decision if fresh_decision == pooled_decision else "Inconclusive",
            decision=fresh_decision if eligible and fresh_decision == pooled_decision else "Inconclusive",
            **{f"fresh_{k}": v for k, v in fresh.items()}, **{f"pooled_{k}": v for k, v in pooled.items()},
        ))
        seal(folder, "COLLECT.sha256", ("PLAN.sha256", "BIND.sha256", "slurm_accounting.tsv", "accounting.tsv",
                                       "pair_dispositions.tsv", "anchor_results.tsv"))


def bind(root):
    """Bind externally submitted held arrays and one held afterany collector. Never submits."""
    worker = runtime()
    folder = worker.stage_dir(STAGE, root)
    with locked(folder / ".bind.lock"):
        require(not (folder / "BIND.sha256").exists(), "Already bound; reconcile saved job IDs")
        sealed_entries(folder / "PLAN.sha256")
        records = binding(folder / "submission.tsv")
        collector = one(folder / "collector_submission.tsv")
        require(collector["collector"].isdigit() and collector["dependency"] == dependency(records),
                "Missing single four-array collector")
        held = list(live_held(records, collector))
        put(folder / "held_jobs.tsv", tuple(held[0]), held)
        check_held(folder, records, collector)
        seal(folder, "BIND.sha256", BIND_MEMBERS)
        verify_binding(folder, verify_plan=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("prepare", "bind", "pair", "collect"))
    parser.add_argument("--approval", type=Path)
    parser.add_argument("--approval-sha256")
    args = parser.parse_args()
    worker = runtime()
    root = worker.ARCHIVES / NAME
    if args.mode == "prepare":
        require(args.approval is not None and args.approval_sha256, "Signed prospective approval required")
        prepare(root, args.approval, args.approval_sha256)
    else:
        {"bind": bind, "pair": run_worker, "collect": collect}[args.mode](root)

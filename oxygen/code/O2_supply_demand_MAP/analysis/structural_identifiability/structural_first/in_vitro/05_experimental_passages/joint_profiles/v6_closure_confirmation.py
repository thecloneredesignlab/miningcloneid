"""Calibrate the three registered narrow V6 directions after frozen-pair review."""

import argparse
from collections import defaultdict
from html import escape
import math
import os
from pathlib import Path
from shutil import copyfile

import calibrate_bootstrap as batch
from scan import ARCHIVES, Run, cpu, digest, read, write
from v6_anchor import prepare
from v6_closure_recovery import OUT, RECOVERY, SEALED, collect_recovery, submit
from v6_confirm_endpoints import point_key
from v6_pair_array import locked, pair_dir
from v6_panel import Links, plot
import v6_precision_followup as previous
from v6_precision_pairs import bounds, decision, execute, precision
from v6_sides import SOURCE, inventory, registered_value
from v6_target_recovery import accounting, utc
from v6_targeted_confirmation import DOMAINS, hypothetical, relevant

ROOT_SEED = 2046120403
TARGET = "a22_buffer_smax_upper"
UPPER, LOWER, WIDTH = ("n_O", "Upper"), ("n_O", "Lower"), ("buffer_n_exp", "Lower")
MODULE = Path(__file__).name
STAGE_CAP = {1: 4399, 2: 4600}


def stage_dir(number):
    return OUT / "stages" / f"stage_{number:02d}"


def union_rows(rows):
    keys = dict.fromkeys(key for row in rows for key in row)
    return [{key: row.get(key, "") for key in keys} for row in rows]


def calibrated_recovery(original, reviewed):
    """Overlay verified records on the original, fixed 1599 and 1400 denominators."""
    assert len(reviewed) == len({r["replicate"] for r in reviewed}) == 19
    assert len({r["seed"] for r in reviewed}) == 19
    assert all(r["source_anchor"] == TARGET and r["old_status"] == "unresolved" and
               r["new_status"] in ("verified", "unresolved") for r in reviewed)
    result = dict(original, stage=0)
    verdicts = []
    for label, threshold, alpha, expected in (("pooled", 0, .05, 19), ("fresh", 199, .025, 16)):
        rows = [r for r in reviewed if int(r["replicate"]) > threshold]
        assert len(rows) == int(original[label + "_unresolved"]) == expected
        verified = [float(r["statistic"]) for r in rows if r["new_status"] == "verified"]
        assert all(math.isfinite(x) and x >= 0 for x in verified)
        k = sum(x >= float(original["observed_statistic"]) for x in verified)
        n = int(original[label + "_total"])
        assert n == (1599 if label == "pooled" else 1400)
        missing = int(original[label + "_unrun"])
        count = int(original[label + "_exceedances"]) + k
        unknown = expected - len(verified)
        good = int(original[label + "_verified"]) + len(verified)
        assert good + unknown + missing == n
        interval = bounds(n, count, unknown + missing, alpha)
        verdict = decision(interval)
        verdicts.append(verdict)
        vals = dict(verified=good, unresolved=unknown, exceedances=count, decision=verdict, **interval)
        result.update({label + "_" + key: val for key, val in vals.items()})
    result["decision"] = verdicts[0] if verdicts[0] == verdicts[1] else "Inconclusive"
    return result


def snapshot(run):
    points = {point_key(r): r for r in read(SEALED / "tested_values.tsv")}
    audits = [*read(OUT / "recovery_calibration.tsv"),
              *(r for p in sorted(OUT.glob("stages/*/anchor_results.tsv")) for r in read(p))]
    for row in audits:
        key = point_key(row)
        points[key] = dict(parameter=row["parameter"], value=row["value"], coordinate=row["coordinate"],
                           decision=row["decision"], source="RED closure calibration",
                           packet=str((OUT / "anchors" / row["anchor"]).relative_to(ARCHIVES))
                           if int(row["stage"]) else str((SEALED / "anchors" / TARGET).relative_to(ARCHIVES)),
                           reason=f'{row["pooled_decision"]} pooled and {row["fresh_decision"]} fresh')
    sides = {(r["parameter"], r["side"]): r for r in inventory(run, list(points.values()))}
    return sides, points, audits


def archive_spec(points, direction, coord):
    name, side = direction
    row, = (p for p in points.values() if p["parameter"] == name and
            abs(float(p["coordinate"]) - coord) <= 1e-12)
    assert row["decision"] == "Inconclusive" and row["packet"]
    return dict(row, side=side)


def seeds(name, code, first, total):
    for i in range(first, total + 1):
        yield dict(parameter=name, root_seed=ROOT_SEED, batch_size=4799, anchor_code=code,
                   replicate=i, seed=ROOT_SEED * 1_000_000 + code * 10_000 + i,
                   rng="PCG64 via NumPy SeedSequence", state_sha256=batch.state_hash([ROOT_SEED, 4799, code, i]))


def extended_prior(source, info):
    n = int(info["pooled_total"])
    assert n == 1599 and source == SEALED / "anchors" / "a11_n_O_upper"
    frozen = read(source / "seed_manifest.tsv")
    assert [int(r["replicate"]) for r in frozen] == list(range(1, n + 1))
    old_generator = ARCHIVES / info["packet"]
    first = previous.original_slots(old_generator, "n_O")
    assert first == frozen[:199]
    first_records = previous.archive_records(old_generator, "n_O", first)
    assert first_records == read(source / "prior_pairs.tsv")
    records = {int(r["replicate"]): r for r in first_records}
    for slot in frozen[199:]:
        idx = int(slot["replicate"])
        terminal = read(pair_dir(source, "n_O", idx) / "pair.tsv")
        if terminal:
            rec, = terminal
            batch.pair_receipt(source, rec)
            assert rec["seed"] == slot["seed"] and int(rec["replicate"]) == idx
            records[idx] = rec
    check = precision(records, n, float(info["observed_statistic"]), 199)
    for group in ("pooled", "fresh"):
        for key in ("total", "verified", "unresolved", "unrun", "exceedances"):
            field = group + "_" + key
            assert check[field] == int(info[field])
    return frozen, [records[i] for i in sorted(records)]


def freeze(run, spec, stage, index, total, packet_info=None):
    name, side, value = spec["parameter"], spec["side"], float(spec["value"])
    code = stage * 10 + index
    label = f"a{code:02d}_{name}_{side.lower()}"
    dest = OUT / "anchors" / label
    dest.mkdir(parents=True, exist_ok=True)
    # A controller restarted during provisioning can validate and reuse the registered packet.
    ready = read(dest / "prepared.tsv")
    if ready:
        row, = ready
        assert (row["parameter"], row["side"], float(row["value"]), int(row["total"])) == (name, side, value, total)
        batch.check_seal(dest / "FREEZE.sha256")
        assert digest(dest / "FREEZE.sha256") == row["input_sha256"]
        return row
    if not spec["packet"]:
        assert os.environ.get("SLURM_JOB_ID") and name == WIDTH[0] and stage == 1
        observed = dest / "observed_fit"
        observed.mkdir(exist_ok=True)
        if not (observed / "FREEZE.sha256").exists():
            if list(observed.rglob("*.tsv")):
                raise RuntimeError("Partial observed fit requires reconciliation before resuming")
            near = []
            for p in read(SEALED / "tested_values.tsv"):
                path = ARCHIVES / p["packet"] / "generator_vectors.tsv"
                if p["parameter"] == name and path.is_file():
                    near.append(dict(coordinate=p["coordinate"], vector=str(path)))
            prepare(observed, dict(parameter=name, value=value, batch=ROOT_SEED, slot=code),
                    list(seeds(name, code, 1, total)), near)
        batch.check_seal(observed / "FREEZE.sha256")
        if not (observed / "anchors.tsv").exists():
            receipt, = read(observed / "observed_receipt.tsv")
            assert int(receipt["qualifying_starts"]) < 2
            write(dest / "disposition.tsv", [dict(parameter=name, value=value, reason="Observed start agreement gate failed")])
            return None
        source = observed
        frozen, prior = [], []
    else:
        source = ARCHIVES / spec["packet"]
        batch.check_seal(source / "FREEZE.sha256")
        if packet_info:
            frozen, prior = extended_prior(source, packet_info)
            observed = ARCHIVES / packet_info["packet"]
        else:
            frozen = previous.original_slots(source, name)
            prior = previous.archive_records(source, name, frozen)
            observed = source
    replay = previous.audit_observed(observed, run, name, value)
    assert abs(run.conf.target_coordinate(name, value) - float(spec["coordinate"])) < 1e-12
    for file in previous.STATIC_FILES:
        assert digest(source / file) == digest(observed / file)
        copyfile(source / file, dest / file)
    write(dest / "generator_replay.tsv", [replay])
    slots = [*frozen, *seeds(name, code, len(frozen) + 1, total)]
    assert len(slots) == total and [int(r["replicate"]) for r in slots] == list(range(1, total + 1))
    for key in ("seed", "state_sha256"):
        assert len({str(r[key]) for r in slots}) == total
    write(dest / "seed_manifest.tsv", slots)
    write(dest / "prior_pairs.tsv", prior)
    write(dest / "prior_failure_count.tsv", [dict(failed=len(frozen) - sum(r["status"] == "verified" for r in prior))])
    files = [dest / f for f in (*previous.STATIC_FILES, "generator_replay.tsv", "seed_manifest.tsv", "prior_failure_count.tsv")]
    if prior:
        files.append(dest / "prior_pairs.tsv")
    batch.write_seal(dest / "FREEZE.sha256", files)
    row = dict(anchor=label, parameter=name, side=side, value=value, coordinate=spec["coordinate"],
               packet=str(observed.relative_to(ARCHIVES)), code=code, stage=stage, inherited_slots=len(frozen),
               total=total, input_sha256=digest(dest / "FREEZE.sha256"), source_sha256=digest(source / "FREEZE.sha256"))
    write(dest / "prepared.tsv", [row])
    return row


def first(run, sides, points):
    for direction, coord in ((WIDTH, .6975), (UPPER, .78), (LOWER, .39)):
        assert relevant(run, sides[direction], coord)
    val = registered_value(run.conf, run.baseline_x(), WIDTH[0], .6975)
    assert abs(val - 2.4831331052955705) < 1e-13
    spec = dict(parameter=WIDTH[0], side=WIDTH[1], coordinate=.6975, value=val, packet="")
    assert point_key(spec) not in points
    row = freeze(run, spec, 1, 1, 1599)
    if not row:
        alternate = archive_spec(points, WIDTH, .70)
        assert relevant(run, sides[WIDTH], .70)
        row = freeze(run, alternate, 1, 4, 1599)
    return [row, freeze(run, archive_spec(points, UPPER, .78), 1, 2, 1599),
            freeze(run, archive_spec(points, LOWER, .39), 1, 3, 1599)]


def forecast(info, fresh):
    old_n, old_k, old_f = (int(info["pooled_" + k]) for k in ("total", "exceedances", "unresolved"))
    n, k, f = (int(info["fresh_" + k]) for k in ("total", "exceedances", "unresolved"))
    lo = math.floor(fresh * k / n)
    hi = math.ceil(fresh * (k + f + int(info["fresh_unrun"])) / n)
    tests = (bounds(old_n + fresh, old_k + lo, old_f + int(info["pooled_unrun"]) + hi - lo, .05),
             bounds(fresh, lo, hi - lo, .025))
    return {prefix + "_" + key: value for prefix, b in zip(("pooled", "fresh"), tests)
            for key, value in dict(b, decision=decision(b)).items()}


def second(run, sides, points, audits):
    latest = {(r["parameter"], r["side"]): r for r in audits if int(r["stage"]) == 1}
    specs, screen = [], []
    for direction, trigger, coordinate, total, index in ((UPPER, "Retained", .80, 4799, 1),
                                                          (LOWER, "Excluded", .41, 1599, 2)):
        result = latest[direction]
        row = dict(parameter=direction[0], side=direction[1], triggering_anchor=result["value"],
                   verdict=result["decision"], required=trigger, followup_coordinate=coordinate, release=False)
        if result["decision"] != trigger or not relevant(run, sides[direction], coordinate):
            row["reason"] = "First-stage decision or active bracket did not qualify"
        else:
            spec = archive_spec(points, direction, coordinate)
            outcomes = hypothetical(run, sides, points, spec)
            info = None
            if direction == UPPER:
                info, = (r for r in read(SEALED / "precision_audit.tsv") if r["anchor"] == "a11_n_O_upper")
                assert int(info["pooled_total"]) == 1599 and info["decision"] == "Inconclusive"
                row.update(forecast(info, 3200))
                v = row["fresh_decision"]
                passes = v != "Inconclusive" and v == row["pooled_decision"] and outcomes[v][0]
            else:
                passes = any(close for close, narrowing in outcomes.values())
            if passes:
                specs.append(freeze(run, spec, 2, index, total, info))
                row.update(release=True, reason="Predeclared branch and bracket gates passed")
            else:
                row["reason"] = "Conservative forecast or bracket closure gate held"
        screen.append(row)
    write(OUT / "conditional_release.tsv", union_rows(screen))
    return specs
def run_pair(number):
    stage = stage_dir(number)
    batch.check_seal(stage / "PLAN.sha256")
    task_id = int(os.environ["SLURM_ARRAY_TASK_ID"])
    task = read(stage / "task_manifest.tsv")[task_id - 1]
    assert int(task["task_id"]) == task_id
    execute(OUT / "anchors" / task["anchor"], task)


def collect(number):
    stage = stage_dir(number)
    batch.check_seal(stage / "PLAN.sha256")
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
            folder = pair_dir(anchor, spec["parameter"], index)
            terminal = read(folder / "pair.tsv")
            execution = read(folder / "execution.tsv")
            state = ledger.get(task["replicate"], {}).get("state", "not_admitted")
            if terminal:
                record, = terminal
                batch.pair_receipt(anchor, record)
                assert record["seed"] == task["seed"] and float(record["fixed_value"]) == float(spec["value"])
                prior[index] = record
            elif state in ("admitted", "technical_failure"):
                prior[index] = dict(status="unresolved", reason="No accepted RED fit receipt")
            record = prior.get(index, {})
            dispositions.append(dict(task, admission=state, result=record.get("status", "unrun"),
                                     reason=record.get("reason", ""), new_cpu_seconds=
                                     execution[0]["new_cpu_seconds"] if execution else ""))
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
    print(f"Stage {number}: {charge['verified']} verified, {charge['unresolved']} unresolved, "
          f"{charge['unrun']} unrun.", flush=True)
    return charge



def stage_tasks(specs, number, previous_job):
    stage = stage_dir(number)
    stage.mkdir(parents=True, exist_ok=True)
    existing = read(stage / "submission.tsv")
    if existing:
        receipt, = existing
        assert int(receipt["stage"]) == number
        batch.check_seal(stage / "PLAN.sha256")
        if not receipt["controller"]:
            receipt["controller"] = submit(MODULE, "control", number, after=f'afterany:{receipt["array"]}')
            write(stage / "submission.tsv", [receipt])
        return
    intent = stage / "submission_intent.tsv"
    if intent.exists():
        raise RuntimeError("Reconcile the existing array submission intent before dispatch")
    seen = previous.historical_seed_index()
    for directory in (previous.OUT, SEALED, OUT):
        for p in directory.glob("anchors/*/seed_manifest.tsv"):
            if directory == OUT and any(p.parent.name == r["anchor"] for r in specs):
                continue
            for seed in read(p):
                for k, pool in seen.items():
                    pool.add(seed[k])
    tasks = []
    for spec in specs:
        path = OUT / "anchors" / spec["anchor"]
        batch.check_seal(path / "FREEZE.sha256")
        assert digest(path / "FREEZE.sha256") == spec["input_sha256"]
        inherited = int(spec["inherited_slots"])
        new = read(path / "seed_manifest.tsv")[inherited:]
        assert len(new) == int(spec["total"]) - inherited
        for slot in new:
            for k, pool in seen.items():
                assert slot[k] not in pool, (spec["anchor"], k, slot["replicate"])
                pool.add(slot[k])
            tasks.append(dict(task_id=len(tasks) + 1, anchor=spec["anchor"], parameter=spec["parameter"],
                              replicate=slot["replicate"], seed=slot["seed"], total=spec["total"],
                              seal_sha256=spec["input_sha256"]))
    assert 0 < len(tasks) <= STAGE_CAP[number]
    write(stage / "anchors.tsv", specs)
    write(stage / "task_manifest.tsv", tasks)
    batch.write_seal(stage / "PLAN.sha256", [stage / "anchors.tsv", stage / "task_manifest.tsv"])
    after = f"afterok:{previous_job}" if previous_job else ""
    write(intent, [dict(stage=number, tasks=len(tasks), plan_sha256=digest(stage / "PLAN.sha256"), utc=utc())])
    job = submit(MODULE, "pair", number, slots=len(tasks), after=after)
    receipt = dict(array=job, controller="", tasks=len(tasks), qos="xxlarge", stage=number, submitted_utc=utc())
    write(stage / "submission.tsv", [receipt])
    receipt["controller"] = submit(MODULE, "control", number, after=f"afterany:{job}")
    write(stage / "submission.tsv", [receipt])
    print(f"Stage {number} submitted {len(tasks)} pairs in RED array {job}.", flush=True)


def preflight(run):
    batch.check_seal(SEALED / "FINAL.sha256")
    batch.check_seal(SOURCE / "SHA256SUMS")
    score = run.model.score(run.conf.unmap(run.baseline_x())[0])["loss"]
    base, = read(SOURCE / "baseline.tsv")
    assert abs(float(base["selected_loss"]) - score) < 1e-7
    assert (run.model.contract, run.model.n, len(run.model.dead), int(run.model.kary.sum())) == ("J", 225, 195, 104)
    old = read(SEALED / "domain_audit.tsv")
    assert len(old) == 3 and all(r["status"] == "Verified" for r in old)
    assert {(r["parameter"], r["domain_side"], float(r["value"])) for r in old} == {
        (name, side, value) for name, (side, value) in DOMAINS.items()}
    copyfile(SEALED / "domain_audit.tsv", OUT / "domain_audit.tsv")


def diagnostics(sides, points):
    probes = {("buffer_smax", "Upper"): (.86, .88, .90), ("k_o_mis", "Upper"): (.20, .24, .27),
              ("mu_hp", "Upper"): (.22, .24, .26), ("p_mis_base", "Lower"): (.78, .79, .80, .81, .82, .83),
              ("p_wgd", "Upper"): (.97, .99, 1.), ("gamma_mu", "Upper"): (.93, .94, 1.)}
    rows = []
    for key, probes_for_side in probes.items():
        for coord in probes_for_side:
            p, = (r for r in points.values() if r["parameter"] == key[0] and
                  abs(float(r["coordinate"]) - coord) < 1e-9)
            packet = ARCHIVES / p["packet"]
            observed = read(packet / "anchors.tsv")
            starts = read(packet / "observed_receipt.tsv")
            generator = read(packet / "generator_vectors.tsv")
            baseline = read(packet / "baseline_vector.tsv")
            selected = {}
            scores = {}
            if observed:
                selected, = observed
                source = packet
                if not (source / "observed/attempts.tsv").is_file():
                    for directory in (OUT, SEALED, previous.OUT):
                        matches = [row for row in read(directory / "precision_audit.tsv")
                                   if point_key(row) == point_key(p) and row.get("packet")]
                        if matches:
                            source = ARCHIVES / matches[0]["packet"]
                            break
                attempts = read(source / "observed/attempts.tsv")
                scores = next((r for r in attempts if r["attempt"] == selected["attempt"]), {})
            deltas = {}
            if generator and baseline:
                deltas = {name[2:]: float(value) - float(baseline[0][name]) for name, value in generator[0].items()
                          if name.startswith("x_") and name[2:] != key[0]}
            ordered = sorted(deltas, key=lambda k: abs(deltas[k]), reverse=True)[:3]
            purpose = "Frozen diagnostic probe"
            if key[0] == "p_mis_base":
                purpose = "Candidate diagnostic pair" if coord in (.80, .83) else "Adjacent-grid cross-check"
            if coord == 1.:
                purpose = "Frozen exact domain face"
            rows.append(dict(parameter=key[0], side=key[1], coordinate=coord, value=p["value"],
                             purpose=purpose, observed_J=selected.get("observed_restricted_J", ""),
                             observed_statistic=selected.get("observed_statistic", ""),
                             qualifying_observed_starts=starts[0]["qualifying_starts"] if starts else "",
                             count_component=scores.get("count_component", ""), death_component=scores.get("death_component", ""),
                             kary_component=scores.get("kary_component", ""),
                             largest_scaled_shifts=", ".join(f"{k} {deltas[k]:+.5f}" for k in ordered),
                             current_evidence=p["decision"], packet=p["packet"], current_support=sides[key]["supported"],
                             current_exclusion=sides[key]["excluded"], release="Deferred",
                             next_gate="Source, observed fit, compensation and pair quality review before any new calibration"))
    write(OUT / "wide_direction_diagnostics.tsv", rows)


def report(run, number, terminal):
    sides, points, audits = snapshot(run)
    old = {(r["parameter"], r["side"]): r for r in read(SEALED / "endpoint_status.tsv")}
    active = []
    for key, side in sides.items():
        if old[key]["status"] != "Unresolved":
            assert old[key]["status"] == side["status"]
            continue
        events = [r for r in audits if (r["parameter"], r["side"]) == key]
        text = ", ".join(f'{float(r["value"]):.12g} {r["decision"]} ({r["pooled_total"]} pairs)' for r in events)
        if side["status"] != "Unresolved":
            why = "Calibrated bracket or retained exact domain face"
        elif key not in (WIDTH, UPPER, LOWER):
            why = "Frozen-pair recovery and diagnostic review only" if key[0] == "buffer_smax" else "Diagnostic review only"
        elif events:
            why = "Registered resolution or calibration threshold remains unmet"
        else:
            why = "Awaiting calibration"
        active.append(dict(side, updated_evidence=text, disposition=why))
    assert len(active) == 9 and len(sides) == 28
    newly = sum(r["status"] != "Unresolved" for r in active)
    write(OUT / "endpoint_status.tsv", list(sides.values()))
    write(OUT / "requested_endpoints.tsv", active)
    write(OUT / "tested_values.tsv", list(points.values()))
    write(OUT / "precision_audit.tsv", union_rows(audits))
    diagnostics(sides, points)
    write(OUT / "progress.tsv", [dict(stage=number, newly_confirmed=newly, confirmed_of_original_17=newly+8,
          still_unresolved=9-newly, status="Closed" if terminal else "In progress", updated_utc=utc())])
    stages = [r for p in OUT.glob("stages/*/accounting.tsv") for r in read(p)]
    recovery, = read(RECOVERY / "accounting.tsv")
    ctrl = sum(float(r["cpu_seconds"]) for p in OUT.glob("controller_cpu_*.tsv") for r in read(p)) / 3600
    write(OUT / "resources.tsv", [dict(pair_red_core_hours=sum(float(r["red_core_hours"]) for r in stages),
          recovery_red_core_hours=recovery["red_core_hours"], controller_process_core_hours=ctrl,
          accounted_core_hours=sum(float(r["red_core_hours"]) for r in [recovery, *stages]) + ctrl,
          submitted_new_pairs=sum(int(r["tasks"]) for r in stages),
          verified_new_pairs=sum(int(r["verified"]) for r in stages),
          unresolved_new_pairs=sum(int(r["unresolved"]) for r in stages),
          unrun_new_pairs=sum(int(r["unrun"]) for r in stages),
          red_failed_array_tasks=sum(int(r["red_task_nonzero_exits"]) for r in [recovery, *stages]),
          old_pairs_reviewed=recovery["tasks"], old_pairs_recovered=recovery["verified"])])
    svg, table = plot(list(sides.values()), list(points.values()), run.conf, OUT / "panel_a_data.tsv")
    (OUT / "endpoint_figure.svg").write_text(svg + "\n")
    body = "".join("<tr>" + "".join(f"<td>{escape(str(r[k]))}</td>" for k in
                   ("parameter", "side", "status", "updated_evidence", "disposition")) + "</tr>" for r in active)
    links = {"endpoint_status.tsv": "All 28 endpoints", "precision_audit.tsv": "Pooled and fresh tail bounds",
             "pair_recovery.tsv": "Frozen pair recovery", "domain_audit.tsv": "Exact domain audit",
             "wide_direction_diagnostics.tsv": "Deferred directions", "resources.tsv": "Resource accounting"}
    if (OUT / "conditional_release.tsv").exists():
        links["conditional_release.tsv"] = "Conditional release decisions"
    html = ('<!doctype html><html lang="en"><head><meta charset="utf-8"><title>Joint endpoint calibration</title>'
            '<style>body{font:16px system-ui;max-width:78rem;margin:2rem auto}table{border-collapse:collapse}'
            'td,th{padding:.45rem;text-align:left;border-bottom:1px solid #ccc}svg{max-width:100%}</style></head>'
            '<body><h1>Three-readout endpoint calibration</h1>'
            f'<p>{newly} of nine open directions were confirmed in this review. {8+newly} of the original 17 '
            'directions are confirmed. Strict donor inheritance applies to the joint count, death classification '
            'and chromosome histogram model. Statistical brackets require a registered width of at most 0.02. '
            'Domain faces retain their registered limits.</p><p>Both pooled 95% and fresh-block 97.5% '
            'Monte Carlo bounds must decide the anchor at 0.05. Unresolved and unrun pairs enter both '
            'conservative decision limits. These pointwise calibration decisions concern the sampled support '
            'component around the joint estimate.</p>' + svg + '<table><thead><tr><th>Parameter</th><th>Estimate</th>'
            '<th>Lower</th><th>Upper</th></tr></thead><tbody>' + table + '</tbody></table><h2>Reopened directions'
            '</h2><table><tr><th>Parameter</th><th>Side</th><th>Status</th><th>Calibration</th><th>Disposition</th>'
            '</tr>' + body + '</table><p>' + ' · '.join(f'<a href="{p}">{t}</a>' for p, t in links.items()) +
            '</p></body></html>\n')
    refs = Links()
    refs.feed(html)
    assert all((OUT / link).is_file() for link in refs.hrefs)
    (OUT / "REPORT.html").write_text(html)
    if terminal:
        folders = [OUT, RECOVERY, *OUT.glob("stages/stage_*")]
        files = {p for d in folders for p in d.iterdir() if p.is_file() and
                 p.suffix in (".tsv", ".sha256", ".svg", ".html")}
        files.update(OUT.glob("anchors/*/FREEZE.sha256"))
        files.update(OUT.glob("anchors/*/observed_fit/FREEZE.sha256"))
        files.update(OUT.glob("anchors/*/disposition.tsv"))
        files.update(RECOVERY.rglob("recovery_pair.tsv"))
        files.update(RECOVERY.rglob("recovery_execution.tsv"))
        batch.write_seal(OUT / "FINAL.sha256", files)
        batch.check_seal(OUT / "FINAL.sha256")


def verify_code():
    root = Path(__file__).resolve().parent
    rows = read(OUT / "controller_code.tsv")
    assert rows and all(digest(root / r["module"]) == r["sha256"] for r in rows)


def control(number, current_job=""):
    assert number in (0, 1, 2)
    assert current_job or number > 0, "Observed fits run only in a RED allocation"
    begun = cpu()
    with locked(OUT / ".controller.lock"):
        verify_code()
        if (OUT / "FINAL.sha256").exists():
            batch.check_seal(OUT / "FINAL.sha256")
            return
        if read(OUT / f"controller_cpu_{number:02d}.tsv"):
            progress = read(OUT / "progress.tsv")
            if not progress or int(progress[0]["stage"]) <= number:
                report(Run(SOURCE), number, not bool(read(stage_dir(number + 1) / "submission.tsv")))
            return
        run = Run(SOURCE)
        if number == 0:
            preflight(run)
            collect_recovery()
            info, = (r for r in read(SEALED / "precision_audit.tsv") if r["anchor"] == TARGET)
            write(OUT / "recovery_calibration.tsv", [calibrated_recovery(info, read(OUT / "pair_recovery.tsv"))])
        else:
            stats = collect(number)
            if not stats["quality_pass"]:
                write(OUT / "hold.tsv", [dict(stage=number, reason="RED receipt quality gate held")])
        specs = []
        if not (OUT / "hold.tsv").exists():
            sides, points, audits = snapshot(run)
            if number == 0:
                specs = first(run, sides, points)
            elif number == 1:
                specs = second(run, sides, points, audits)
        if specs:
            stage_tasks(specs, number + 1, current_job)
        write(OUT / f"controller_cpu_{number:02d}.tsv", [dict(stage=number, job_id=current_job or "Receipt collection",
                                                            cpu_seconds=cpu() - begun)])
        report(run, number, not specs)


def launch():
    with locked(OUT / ".controller.lock"):
        if read(OUT / "controller_launch.tsv"):
            verify_code()
            return
        names = set(previous.CODE_FILES) | {MODULE, "v6_targeted_confirmation.py", "v6_target_recovery.py",
                                            "v6_closure_recovery.py"}
        root = Path(__file__).resolve().parent
        write(OUT / "controller_code.tsv", [dict(module=n, sha256=digest(root / n)) for n in sorted(names)])
        job, = read(RECOVERY / "submission.tsv")
        assert int(job["tasks"]) == 19
        intent = OUT / "controller_launch_intent.tsv"
        if intent.exists():
            raise RuntimeError("Reconcile the existing controller launch intent before dispatch")
        write(intent, [dict(recovery_array=job["array"], utc=utc())])
        controller = submit(MODULE, "control", 0, after=f"afterany:{job['array']}")
        write(OUT / "controller_launch.tsv", [dict(job_id=controller, recovery_array=job["array"], utc=utc())])
        print(f"Recovery collector and first observed anchor job {controller}.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("launch", "control", "pair", "receipt-control"))
    parser.add_argument("number", type=int, nargs="?", default=0)
    args = parser.parse_args()
    if args.mode == "launch":
        launch()
    elif args.mode == "pair":
        run_pair(args.number)
    elif args.mode == "control":
        control(args.number, os.environ["SLURM_JOB_ID"])
    else:
        control(args.number)

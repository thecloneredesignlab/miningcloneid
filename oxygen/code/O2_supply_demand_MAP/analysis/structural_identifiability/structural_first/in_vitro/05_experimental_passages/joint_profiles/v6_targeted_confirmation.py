"""Narrow open V6 endpoint brackets with a capped set of paired RED refits."""

import argparse
from collections import defaultdict
from html import escape
import math
import os
from pathlib import Path
from shutil import copyfile

from scipy.stats import betabinom

import calibrate_bootstrap as batch
from scan import ARCHIVES, Run, cpu, digest, read, write
import v6_precision_followup as previous
from v6_anchor import prepare
from v6_confirm_endpoints import point_key, scheduler
from v6_pair_array import locked, pair_dir
from v6_panel import Links, plot
from v6_precision_pairs import bounds, decision, execute, precision
from v6_sides import SOURCE, RESOLUTION, inventory, registered_value
from v6_target_recovery import (OUT, RECOVERY, SEALED, TARGETS, accounting, collect_recovery,
                                recovery_folder, submit, utc)

SEED_ROOT = 2046120402
INITIAL = (
    ("n_O", "Upper", 4.00002),
    ("n_O", "Lower", 2.0000600000000004),
    ("buffer_n_exp", "Lower", 2.7194646658430752),
)
DOMAINS = {"gamma_growth": ("Lower", 1.5), "p_wgd": ("Upper", .001), "gamma_mu": ("Upper", 3.5)}
RESERVES = {
    ("n_O", "Upper"): (.78,),
    ("buffer_n_exp", "Lower"): (.706034808,),
    ("n_O", "Lower"): (.41, .39),
    ("buffer_smax", "Upper"): (.90, .86, .88),
    ("k_o_mis", "Upper"): (.20, .27, .24),
    ("mu_hp", "Upper"): (.22, .26, .24),
    ("p_mis_base", "Lower"): (.78, .79),
    ("p_wgd", "Upper"): (.99, .97, .98),
    ("gamma_growth", "Lower"): (.005234370,),
    ("gamma_mu", "Upper"): (.98,),
}


def stage_dir(number):
    return OUT / "stages" / f"stage_{number:02d}"


def archived_rows():
    return {(r["parameter"], r["side"]): r for r in read(SEALED / "endpoint_status.tsv")}


def recovery_updates():
    results = {r["anchor"]: r for r in read(SEALED / "precision_audit.tsv")}
    recovered = defaultdict(list)
    for row in read(OUT / "pair_recovery.tsv"):
        if row["new_status"] == "verified":
            recovered[row["source_anchor"]].append(row)
    updates = []
    for anchor in TARGETS:
        source = results[anchor]
        result = dict(source, stage=0)
        initial = int(source["inherited_slots"])
        decisions = []
        for label, alpha, start in (("pooled", .05, 0), ("fresh", .025, initial)):
            rows = [r for r in recovered[anchor] if int(r["replicate"]) > start]
            n, v, f, k, u = (int(source[f"{label}_{field}"]) for field in
                              ("total", "verified", "unresolved", "exceedances", "unrun"))
            k += sum(float(r["statistic"]) >= float(source["observed_statistic"]) for r in rows)
            f -= len(rows)
            v += len(rows)
            assert v + f + u == n
            interval = bounds(n, k, f + u, alpha)
            verdict = decision(interval)
            values = dict(verified=v, unresolved=f, exceedances=k, decision=verdict, **interval)
            result.update({f"{label}_{field}": val for field, val in values.items()})
            decisions.append(verdict)
        result["decision"] = decisions[0] if decisions[0] == decisions[1] else "Inconclusive"
        updates.append(result)
    return updates


def snapshot(run):
    original = read(SEALED / "tested_values.tsv")
    points = {point_key(r): r for r in original}
    latest = {}
    for result in [*read(OUT / "recovery_calibration.tsv"),
                   *(r for p in sorted((OUT / "stages").glob("*/anchor_results.tsv")) for r in read(p))]:
        row = dict(parameter=result["parameter"], value=result["value"], coordinate=result["coordinate"],
                   decision=result["decision"], source="RED targeted endpoint calibration",
                   packet=result["packet"] if int(result["stage"]) == 0 else
                   str((OUT / "anchors" / result["anchor"]).relative_to(ARCHIVES)),
                   reason=f'{result["fresh_decision"]} fresh and {result["pooled_decision"]} pooled at '
                          f'{result["pooled_total"]} pairs')
        key = point_key(row)
        points[key] = row
        latest[key] = result
    sides = {(r["parameter"], r["side"]): r for r in inventory(run, list(points.values()))}
    return sides, points, latest


def direction_bounds(conf, side):
    name = side["parameter"]
    return sorted(conf.target_coordinate(name, float(v))
                  for v in (side["supported"], side["excluded"] or side["domain_bound"]))


def relevant(run, side, coordinate, face=False):
    low, high = direction_bounds(run.conf, side)
    if side["status"] != "Unresolved":
        return False
    return (low + 1e-10 < coordinate < high - 1e-10 or
            face and min(abs(coordinate-low), abs(coordinate-high)) <= 1e-10)


def hypothetical(run, sides, points, spec):
    side_key = spec["parameter"], spec["side"]
    old = sides[side_key]
    lo, hi = direction_bounds(run.conf, old)
    key = point_key(spec)
    tested = dict(points)
    outcomes = {}
    for verdict in ("Retained", "Excluded"):
        tested[key] = dict(spec, decision=verdict)
        new, = (s for s in inventory(run, list(tested.values()))
                if (s["parameter"], s["side"]) == side_key)
        left, right = direction_bounds(run.conf, new)
        closes = new["status"] != "Unresolved"
        outcomes[verdict] = (closes, max(0., (hi - lo) - (right - left)))
    return outcomes


def first_specs(run, sides, points):
    rows = []
    for name, side, value in INITIAL:
        row = previous.lookup(points.values(), name, value)
        spec = dict(row, side=side)
        if relevant(run, sides[name, side], float(spec["coordinate"])):
            rows.append(spec)
    return rows


def summary_for_source(path):
    direct = read(path / "calibration.tsv")
    if direct:
        return direct[0]
    rows = read(path.parents[1] / "anchor_results.tsv")
    return next((r for r in rows if r["anchor"] == path.name), {})


def projected_p(outcome, old, fresh=1400):
    """Rank existing probes using their frozen 199 draws as a planning prior."""
    k = int(old.get("verified_exceedances", 10))
    f = int(old.get("unresolved", 0)) + int(old.get("unrun", 0))
    n = 199
    remaining = math.ceil(fresh * f / n)
    if outcome == "Excluded":
        passing = [j for j in range(round(.05 * fresh) + 1)
                   if decision(bounds(fresh, j, remaining, .025)) == outcome
                   and decision(bounds(n + fresh, k + j, f + remaining, .05)) == outcome]
        return float(betabinom.cdf(max(passing), fresh, k + f + .5, n - k - f + .5)) if passing else 0.
    passing = [j for j in range(round(.05 * fresh), round(.09 * fresh))
               if decision(bounds(fresh, j, 0, .025)) == outcome
               and decision(bounds(n + fresh, k + j, 0, .05)) == outcome]
    return float(betabinom.sf(min(passing) - 1, fresh, k + .5, n - k + .5)) if passing else 0.


def reserve_specs(run, sides, points, latest):
    options = []
    for (name, side), locations in RESERVES.items():
        if name == "gamma_mu":
            outer = previous.lookup(points.values(), name, 3.5)
            if outer["decision"] != "Excluded":
                continue
        for coordinate in locations:
            candidates = [p for p in points.values() if p["parameter"] == name and
                          abs(float(p["coordinate"]) - coordinate) <= 1e-9]
            if not candidates or not relevant(run, sides[name, side], coordinate):
                continue
            row, = candidates
            if point_key(row) in latest or row["decision"] != "Inconclusive":
                continue
            if name == "p_wgd" and coordinate < .99:
                outer = next(p for p in points.values() if p["parameter"] == name and
                             abs(float(p["coordinate"]) - (.99 if coordinate == .97 else 1.)) < 1e-9)
                if outer["decision"] != "Excluded":
                    continue
            spec = dict(row, side=side)
            outcomes = hypothetical(run, sides, points, spec)
            old = summary_for_source(ARCHIVES / row["packet"])
            chance = {v: projected_p(v, old) for v in outcomes}
            score = sum(chance[v] * (width + .06 * closes)
                        for v, (closes, width) in outcomes.items())
            if score > 0:
                options.append(dict(spec, priority=score, projected_exclusion=chance["Excluded"],
                                    projected_retention=chance["Retained"],
                                    can_close=any(c for c, _ in outcomes.values())))
    # Add an unregistered midpoint only for an actual gap with no archived probes to resolve it.
    for (name, side), r in sides.items():
        if r["status"] != "Unresolved" or not r["excluded"]:
            continue
        lo, hi = direction_bounds(run.conf, r)
        if any(p["parameter"] == name and lo + 1e-9 < float(p["coordinate"]) < hi - 1e-9
               for p in points.values()):
            continue
        coordinate = (lo + hi) / 2
        value = registered_value(run.conf, run.baseline_x(), name, coordinate)
        options.append(dict(parameter=name, side=side, value=value, coordinate=coordinate,
                            decision="Inconclusive", source="Unprobed registered gap", packet="",
                            reason="No archived anchor inside the active bracket", priority=.001,
                            projected_exclusion="", projected_retention="", can_close=hi-lo <= .04+1e-12))
    options.sort(key=lambda r: (-float(r["priority"]), r["parameter"], float(r["coordinate"])))
    selected = []
    directions = set()
    for row in options:
        key = row["parameter"], row["side"]
        if key not in directions and len(selected) < 4:
            directions.add(key)
            selected.append(row)
    selected_keys = {point_key(r) for r in selected}
    write(OUT / "reserve_ranking.tsv", [dict(r, selected=point_key(r) in selected_keys) for r in options])
    return selected


def extension_specs(run, sides, points, latest):
    cases = {}
    for r in read(SEALED / "precision_audit.tsv"):
        cases[point_key(r)] = r
    cases.update(latest)
    eligible, screening = [], []
    fresh = 3200
    for key, info in cases.items():
        if int(info["pooled_total"]) != 1599 or info["decision"] != "Inconclusive":
            continue
        row = points[key]
        spec = dict(row, side=info["side"])
        side = sides[info["parameter"], info["side"]]
        face = info["parameter"] in DOMAINS and float(info["value"]) == DOMAINS[info["parameter"]][1]
        if not relevant(run, side, float(row["coordinate"]), face=face):
            continue
        outcomes = hypothetical(run, sides, points, spec)
        n, k, f = (int(info["fresh_" + field]) for field in ("total", "exceedances", "unresolved"))
        old_k, old_f = (int(info["pooled_" + field]) for field in ("exceedances", "unresolved"))
        low = math.floor(fresh * k / n)
        high = math.ceil(fresh * (k + f) / n)
        fresh_bound = bounds(fresh, low, high-low, .025)
        pooled_bound = bounds(1599 + fresh, old_k+low, old_f+high-low, .05)
        predicted = decision(fresh_bound)
        chosen = (predicted != "Inconclusive" and predicted == decision(pooled_bound)
                  and outcomes[predicted][0])
        screening.append(dict(parameter=info["parameter"], side=info["side"], value=info["value"],
                              fresh=decision(fresh_bound), pooled=decision(pooled_bound),
                              fresh_lower=fresh_bound["cp_lower"], fresh_upper=fresh_bound["cp_upper"],
                              pooled_lower=pooled_bound["cp_lower"], pooled_upper=pooled_bound["cp_upper"],
                              eligible=chosen))
        if chosen:
            margin = min(fresh_bound["cp_lower"], pooled_bound["cp_lower"]) - .05 if predicted == "Retained" else (
                .05 - max(fresh_bound["cp_upper"], pooled_bound["cp_upper"]))
            packet = (str((SEALED / "anchors" / info["anchor"]).relative_to(ARCHIVES))
                      if int(info["stage"]) == 0 else spec["packet"])
            eligible.append((margin, dict(spec, packet=packet, prior_result=info)))
    write(OUT / "large_extension_screening.tsv", screening)
    eligible.sort(key=lambda r: (-r[0], r[1]["parameter"]))
    return [eligible[0][1]] if eligible else []


def make_slots(name, code, first, total):
    for i in range(first, total + 1):
        yield dict(parameter=name, root_seed=SEED_ROOT, batch_size=4799, anchor_code=code,
                   replicate=i, seed=SEED_ROOT * 1_000_000 + code * 10_000 + i,
                   rng="PCG64 via NumPy SeedSequence", state_sha256=batch.state_hash([SEED_ROOT, 4799, code, i]))


def existing_extension_records(spec, prior_dir):
    info = spec["prior_result"]
    n = int(info["pooled_total"])
    slots = read(prior_dir / "seed_manifest.tsv")[:n]
    rows = {int(r["replicate"]): r for r in read(prior_dir / "prior_pairs.tsv")}
    prior_out = (prior_dir.parents[1] == SEALED)
    for slot in slots[int(info["inherited_slots"]):]:
        i = int(slot["replicate"])
        pair = pair_dir(prior_dir, slot["parameter"], i)
        record = read(pair / "pair.tsv")
        if record:
            r, = record
            batch.pair_receipt(prior_dir, r)
            assert r["seed"] == slot["seed"]
            rows[i] = r
    if prior_out:
        for row in read(OUT / "pair_recovery.tsv"):
            if row["source_anchor"] != prior_dir.name or row["new_status"] != "verified":
                continue
            old = rows[int(row["replicate"])]
            recovered, = read(recovery_folder(dict(row, anchor=row["source_anchor"])) / "recovery_pair.tsv")
            assert old["observations_sha256"] == recovered["observations_sha256"]
            rows[int(row["replicate"])] = recovered
    recalculated = precision(rows, n, float(info["observed_statistic"]), int(info["inherited_slots"]))
    for field in ("pooled_verified", "pooled_exceedances", "pooled_unresolved", "pooled_unrun",
                  "fresh_verified", "fresh_exceedances", "fresh_unresolved"):
        assert recalculated[field] == int(info[field]), (spec["parameter"], field)
    return slots, [rows[i] for i in sorted(rows)]


def prepare_anchor(run, spec, number, index):
    name, side, value = spec["parameter"], spec["side"], float(spec["value"])
    code = number * 10 + index
    label = f"a{code:02d}_{name}_{side.lower()}"
    dest = OUT / "anchors" / label
    dest.mkdir(parents=True)
    design = dict(anchor=label, parameter=name, side=side, value=value, coordinate=spec["coordinate"],
                  packet=spec["packet"], code=code, stage=number)
    total = 4799 if number == 3 else 1599
    if not spec["packet"]:
        source = dest / "observed_fit"
        source.mkdir()
        design.update(packet=str(source.relative_to(ARCHIVES)))
        old_points = read(SEALED / "tested_values.tsv")
        neighbors = []
        for p in old_points:
            if p["parameter"] == name:
                generator = ARCHIVES / p["packet"] / "generator_vectors.tsv"
                if generator.is_file():
                    neighbors.append(dict(coordinate=p["coordinate"], vector=str(generator)))
        setup = dict(parameter=name, value=value, batch=SEED_ROOT, slot=code)
        prepare(source, setup, list(make_slots(name, code, 1, total)), neighbors)
        if not (source / "anchors.tsv").is_file():
            write(dest / "disposition.tsv", [dict(design, status="Observed fit did not pass")])
            return None
        frozen, prior = [], []
        observed_dir = source
    else:
        source = ARCHIVES / spec["packet"]
        batch.check_seal(source / "FREEZE.sha256")
        if number == 3:
            frozen, prior = existing_extension_records(spec, source)
            prior_info = spec["prior_result"]
            observed_dir = ARCHIVES / prior_info["packet"]
        else:
            frozen = previous.original_slots(source, name)
            prior = previous.archive_records(source, name, frozen)
            observed_dir = source
    face = DOMAINS.get(name) == (side, value)
    audited = previous.audit_observed(observed_dir, run, name, value, side if face else "")
    for filename in previous.STATIC_FILES:
        assert digest(source / filename) == digest(observed_dir / filename)
        copyfile(source / filename, dest / filename)
    write(dest / "generator_replay.tsv", [audited])
    slots = [*frozen, *make_slots(name, code, len(frozen) + 1, total)]
    assert len(slots) == total and len({r["seed"] for r in slots}) == total
    write(dest / "seed_manifest.tsv", slots)
    write(dest / "prior_pairs.tsv", prior)
    write(dest / "prior_failure_count.tsv", [dict(failed=len(frozen) - sum(r["status"] == "verified" for r in prior))])
    batch.write_seal(dest / "FREEZE.sha256", [f for f in dest.iterdir() if f.is_file()])
    return dict(design, inherited_slots=len(frozen), total=total,
                input_sha256=digest(dest / "FREEZE.sha256"), source_sha256=digest(source / "FREEZE.sha256"))


def stage_tasks(specs, number, previous_job=""):
    stage = stage_dir(number)
    stage.mkdir(parents=True, exist_ok=False)
    tasks, seeds = [], previous.historical_seed_index()
    manifests = [*SEALED.glob("anchors/*/seed_manifest.tsv"), *OUT.glob("anchors/*/seed_manifest.tsv")]
    prepared = {r["anchor"]: int(r["inherited_slots"]) for r in specs}
    for path in manifests:
        own = prepared.get(path.parent.name) if path.is_relative_to(OUT) else None
        frozen = read(path)
        for row in frozen if own is None else frozen[:own]:
            for key, pool in seeds.items():
                pool.add(row[key])
    for spec in specs:
        n = int(spec["inherited_slots"])
        sealed = OUT / "anchors" / spec["anchor"]
        assert digest(sealed / "FREEZE.sha256") == spec["input_sha256"]
        new = read(sealed / "seed_manifest.tsv")[n:]
        assert len(new) == int(spec["total"]) - n
        for row in new:
            for key, pool in seeds.items():
                assert row[key] not in pool, (key, row["replicate"])
                pool.add(row[key])
            tasks.append(dict(task_id=len(tasks) + 1, anchor=spec["anchor"], parameter=spec["parameter"],
                              replicate=row["replicate"], seed=row["seed"], total=spec["total"],
                              seal_sha256=spec["input_sha256"]))
    caps = {1: 4200, 2: 6396, 3: 3200}
    assert 0 < len(tasks) <= caps[number]
    write(stage / "anchors.tsv", specs)
    write(stage / "task_manifest.tsv", tasks)
    batch.write_seal(stage / "PLAN.sha256", [stage / "task_manifest.tsv", stage / "anchors.tsv"])
    dependency = f"afterok:{previous_job}" if previous_job else ""
    job = submit(Path(__file__).name, "pair", number, slots=len(tasks), after=dependency)
    receipt = dict(array=job, controller="", tasks=len(tasks), qos="xxlarge", stage=number, submitted_utc=utc())
    write(stage / "submission.tsv", [receipt])
    receipt["controller"] = submit(Path(__file__).name, "control", number, after=f"afterany:{job}")
    write(stage / "submission.tsv", [receipt])
    print(f"Stage {number} submitted {len(tasks)} tasks in {job}; collector {receipt['controller']}.", flush=True)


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


def publish(run, stage, terminal=False):
    sides, points, latest = snapshot(run)
    prior = archived_rows()
    active = []
    for key, row in sides.items():
        if prior[key]["status"] != "Unresolved":
            assert row["status"] == prior[key]["status"]
            continue
        outcomes = [r for r in latest.values() if (r["parameter"], r["side"]) == key]
        evidence = "; ".join(f'{float(r["value"]):.9g} {r["decision"].lower()} at {r["pooled_total"]} pairs'
                             for r in outcomes)
        if row["status"] != "Unresolved":
            reason = ""
        elif (OUT / "hold.tsv").exists():
            reason = "Quality hold on RED paired receipts"
        elif not row["excluded"]:
            reason = "The exact domain face remains inconclusive and no narrow interior bracket qualifies"
        elif any(r["decision"] == "Inconclusive" for r in outcomes):
            reason = "A tested anchor remains inconclusive and the retained-to-excluded gap exceeds 0.02"
        else:
            reason = "The retained-to-excluded gap exceeds 0.02"
        active.append(dict(row, updated_evidence=evidence, remaining_reason=reason))
    assert len(active) == 10 and len(sides) == 28
    confirmed = sum(r["status"] != "Unresolved" for r in active)
    write(OUT / "endpoint_status.tsv", list(sides.values()))
    write(OUT / "requested_endpoints.tsv", active)
    write(OUT / "tested_values.tsv", list(points.values()))
    # Normalize the columns because recovered and newly generated anchor receipts
    # retain different provenance fields.
    columns = list(dict.fromkeys(k for r in latest.values() for k in r))
    write(OUT / "precision_audit.tsv", [{k: r.get(k, "") for k in columns} for r in latest.values()])
    write(OUT / "progress.tsv", [dict(stage=stage, newly_confirmed=confirmed,
          confirmed_of_original_17=confirmed + 7, still_unresolved=10-confirmed,
          status="Complete" if terminal and confirmed == 10 else
          "Closed with unresolved endpoints" if terminal else "In progress", updated_utc=utc())])
    rounds = [r for p in sorted((OUT / "stages").glob("*/accounting.tsv")) for r in read(p)]
    recovery, = read(RECOVERY / "accounting.tsv")
    ctrl = sum(float(r["cpu_seconds"]) for p in OUT.glob("controller_cpu_*.tsv") for r in read(p)) / 3600
    write(OUT / "resources.tsv", [dict(
        pair_red_core_hours=sum(float(r["red_core_hours"]) for r in rounds),
        recovery_red_core_hours=recovery["red_core_hours"], controller_process_core_hours=ctrl,
        accounted_core_hours=sum(float(r["red_core_hours"]) for r in [*rounds, recovery]) + ctrl,
        submitted_new_pairs=sum(int(r["tasks"]) for r in rounds),
        verified_new_pairs=sum(int(r["verified"]) for r in rounds),
        unresolved_new_pairs=sum(int(r["unresolved"]) for r in rounds),
        unrun_new_pairs=sum(int(r["unrun"]) for r in rounds),
        red_failed_array_tasks=sum(int(r["red_task_nonzero_exits"]) for r in [*rounds, recovery]),
        old_pairs_reviewed=recovery["tasks"], old_pairs_recovered=recovery["verified"],
        old_pairs_still_unresolved=recovery["unresolved"])])
    svg, table = plot(list(sides.values()), list(points.values()), run.conf, OUT / "panel_a_data.tsv")
    (OUT / "endpoint_figure.svg").write_text(svg + "\n")
    rows = "".join("<tr>" + "".join(f"<td>{escape(str(r[k]))}</td>" for k in
        ("parameter", "side", "status", "updated_evidence", "remaining_reason")) + "</tr>" for r in active)
    html = (
        '<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width">'
        '<title>V6 three-readout targeted endpoint confirmation</title>'
        '<style>body{font-family:system-ui,sans-serif;max-width:76rem;margin:2rem auto;padding:1rem;color:#172f43}'
        'table{border-collapse:collapse;width:100%}td,th{padding:.5rem;border-bottom:1px solid #cad4d9;text-align:left}'
        'small{display:block}svg{width:100%;height:auto}</style></head><body>'
        '<h1>V6 three-readout targeted endpoint confirmation</h1>'
        f'<p>{confirmed} of the ten reopened directions meet the confirmation rule. '
        f'{confirmed+7} of the original 17 are confirmed.</p>'
        '<p>The score combines corrected visible counts, measured death classifications and chromosome '
        'histograms under strict donor inheritance. Confirmation requires a bracket at most 0.02 wide on '
        'the registered scale or calibrated retention at a fixed domain face.</p>'
        '<p>Frozen pairs retain their original outcomes unless an audited replay verifies the missing fit arm. '
        'An expanded calibration uses concordant pooled and independent new-block decisions. Failed and unrun '
        'pairs are included in the conservative tail bounds.</p>'
        f'{svg}<table><caption>All 14 mechanism parameters</caption><thead><tr>'
        '<th>Mechanism</th><th>Joint estimate</th><th>Lower side</th><th>Upper side</th></tr></thead>'
        f'<tbody>{table}</tbody></table>'
        '<h2>Ten reopened endpoint directions</h2><table><thead><tr><th>Mechanism</th><th>Side</th>'
        '<th>Status</th><th>Updated evidence</th><th>Reason open</th></tr></thead>'
        f'<tbody>{rows}</tbody></table>'
        '<p><a href="endpoint_status.tsv">Endpoint evidence</a> · '
        '<a href="precision_audit.tsv">Tail bounds</a> · <a href="pair_recovery.tsv">Frozen pair recovery</a> · '
        '<a href="domain_audit.tsv">Fixed domain checks</a> · <a href="resources.tsv">CPU usage</a></p></body></html>\n')
    links = Links()
    links.feed(html)
    assert len(set(links.ids)) == len(links.ids) and all((OUT / p).is_file() for p in links.hrefs)
    (OUT / "REPORT.html").write_text(html)
    if terminal:
        files = [p for p in OUT.iterdir() if p.is_file() and p.suffix in (".tsv", ".html", ".svg")]
        files.extend(p for folder in (stage_dir(0).parent, RECOVERY) for p in folder.rglob("*")
                     if p.is_file() and (p.parent == RECOVERY or p.name == "recovery_pair.tsv"
                                         or p.parent.parent == stage_dir(0).parent)
                     and p.suffix in (".tsv", ".sha256"))
        files.extend(p for p in (OUT / "anchors").glob("*/FREEZE.sha256"))
        batch.write_seal(OUT / "FINAL.sha256", files)
        batch.check_seal(OUT / "FINAL.sha256")
        print(f"Terminal: {confirmed} of 10 newly closed, {10-confirmed} still open.", flush=True)


def verify_code():
    directory = Path(__file__).resolve().parent
    for r in read(OUT / "code_receipt.tsv"):
        assert digest(directory / r["module"]) == r["sha256"]


def control(number, current_job=""):
    verify_code()
    begun = cpu()
    with locked(OUT / ".controller.lock"):
        assert not (OUT / "FINAL.sha256").exists()
        if number == 0:
            collect_recovery()
            write(OUT / "recovery_calibration.tsv", recovery_updates())
        else:
            charge = collect(number)
            if not charge["quality_pass"]:
                write(OUT / "hold.tsv", [dict(stage=number, reason="RED receipt quality gate did not pass")])
        run = Run(SOURCE)
        if number == 0:
            batch.check_seal(SEALED / "FINAL.sha256")
            batch.check_seal(SOURCE / "SHA256SUMS")
            score = run.model.score(run.conf.unmap(run.baseline_x())[0])["loss"]
            base, = read(SOURCE / "baseline.tsv")
            assert abs(float(base["selected_loss"]) - score) < 1e-7
            assert (run.model.contract, run.model.n, len(run.model.dead), int(run.model.kary.sum())) == (
                "J", 225, 195, 104)
            before = read(SEALED / "precision_audit.tsv")
            domains = []
            for name, (side, value) in DOMAINS.items():
                r, = (r for r in before if r["parameter"] == name and float(r["value"]) == value)
                domains.append(previous.audit_observed(ARCHIVES / r["packet"], run, name, value, side))
            write(OUT / "domain_audit.tsv", domains)
        sides, points, latest = snapshot(run)
        specs, next_stage = [], number + 1
        if not (OUT / "hold.tsv").exists():
            if number == 0:
                specs = first_specs(run, sides, points)
                if not specs:
                    specs, next_stage = reserve_specs(run, sides, points, latest), 2
            elif number == 1:
                specs = reserve_specs(run, sides, points, latest)
                if not specs:
                    specs, next_stage = extension_specs(run, sides, points, latest), 3
            elif number == 2:
                specs = extension_specs(run, sides, points, latest)
        prepared = []
        for i, spec in enumerate(specs, 1):
            if not current_job and not spec["packet"]:
                raise ValueError("An observed fit for a new grid point must run in the RED controller")
            row = prepare_anchor(run, spec, next_stage, i)
            if row:
                prepared.append(row)
        if prepared:
            stage_tasks(prepared, next_stage, current_job)
        write(OUT / f"controller_cpu_{number:02d}.tsv", [dict(stage=number,
              job_id=current_job or "RED receipt collection", cpu_seconds=cpu()-begun)])
        publish(run, number, terminal=not prepared)


def launch():
    directory = Path(__file__).resolve().parent
    with locked(OUT / ".controller.lock"):
        assert not (OUT / "controller_launch.tsv").exists()
        files = [*previous.CODE_FILES, Path(__file__).name, "v6_target_recovery.py"]
        write(OUT / "code_receipt.tsv", [dict(module=n, sha256=digest(directory / n)) for n in files])
        job, = read(RECOVERY / "submission.tsv")
        controller = submit(Path(__file__).name, "control", 0, after=f"afterany:{job['array']}")
        write(OUT / "controller_launch.tsv", [dict(job_id=controller, recovery_array=job["array"], utc=utc())])
        print(f"Submitted recovery collector {controller}.", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode", choices=("launch", "control", "pair", "receipt-control"))
    cli.add_argument("number", nargs="?", default=0, type=int)
    args = cli.parse_args()
    if args.mode == "launch":
        launch()
    elif args.mode == "pair":
        run_pair(args.number)
    elif args.mode == "control":
        control(args.number, os.environ["SLURM_JOB_ID"])
    else:
        control(args.number)

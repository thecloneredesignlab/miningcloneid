"""Run the registered V7 confirmation tests for four unresolved endpoint directions."""

import argparse
import fcntl
import math
import os
from pathlib import Path

import numpy as np

from fit import saved
from records import digest, read, write
from support_alpha_recovery import verify_hashes
from support_bootstrap import exact_score, load_vector, mapping, outcomes, prepare_anchor, qualified, summarize_draws
from support_endpoint_confirmation import (
    P_ARCHIVE, P_AUDIT_EXCEEDANCES, P_AUDIT_FAILURES, P_AUDIT_LIMIT, P_AUDIT_TOTAL,
    archived_generator, make_manifest, p_audit_gate, verify_witness, write_complete,
)
from support_endpoint_followup import audit_seeds, context, submit, worker
from support_endpoints import RESOLUTION, TOL, native
from support_full_range import anchor_catalog, apply_results, frozen_recovery, ranges_table, replay_and_seed
from support_o2_crit_array import collect_pairs
from support_p_misseg_frozen_recovery import verify_archive
from support_priority_recovery import failed_arms, recover_pair
from support_priority_recovery_stage2 import side_key, sides
from support_priority_recovery_stage3 import replay_sides


PREVIOUS = "20261204_v7_endpoint_confirmation_01"
EXPLORATION = "20261204_v7_endpoint_exploration_01"
FOLLOWUP = "20261204_v7_endpoint_followup_01"
FULL_RANGE = "20261204_v7_full_range_01"
N_ARCHIVE = "n_o_lower_precision"
P_MAIN_ARCHIVE = "p_mis_base_lower_19408"
P_ANCHOR = "p_mis_base_lower_19408_four"
PRIORITY = (
    ("n_o_lower_precision_four", "n_O", "Lower", 2.3038367729004157, 12799, N_ARCHIVE),
)
REMAINING = (
    ("k_o_mis_upper_270e6", "k_o_mis", "Upper", 2.70e-5, 6399, ""),
    ("k_o_mis_upper_350e6", "k_o_mis", "Upper", 3.50e-5, 6399, ""),
    ("mu_hp_upper_0086", "mu_hp", "Upper", 0.0086, 3199, ""),
    ("mu_hp_upper_0112", "mu_hp", "Upper", 0.0112, 6399, ""),
    (P_ANCHOR, "p_mis_base", "Lower", 0.0019407667236782133, 6399, P_MAIN_ARCHIVE),
)
RESERVES = {
    "k_reserve": ("k_o_mis", "Upper", 0.04),
    "mu_reserve_1": ("mu_hp", "Upper", 0.08),
    "mu_reserve_2": ("mu_hp", "Upper", 0.04),
}
GROUPS = ("priority", "remaining", *RESERVES, "p_reserve")
RESERVE_PAIRS = 6399
MAX_PAIRS = 67190
SEED_NAMESPACE = "20261204-v7-four-direction-confirmation-v1"


def schedule(root, output, group, stage, action, **kwargs):
    return submit(root, output, group, stage, action, entrypoint=__file__, job_prefix="v7-four", **kwargs)


def check_plan():
    priority = sum(r[4] for r in PRIORITY)
    main = priority + sum(r[4] for r in REMAINING)
    names = {r[0] for r in (*PRIORITY, *REMAINING)}
    targets = {r[1:3] for r in (*PRIORITY, *REMAINING)}
    if (len(names), len(targets), priority, main, main + (len(RESERVES) + 1) * RESERVE_PAIRS) != (6, 4, 12799, 41594, MAX_PAIRS):
        raise ValueError("The campaign differs from the approved anchor inventory or pair budget")
    return targets


def check_seeds(output, prior):
    audit_seeds(output, prior, older=tuple(prior.parent / run for run in (EXPLORATION, FOLLOWUP, FULL_RANGE)), max_pairs=MAX_PAIRS)


def preflight(output, source, stage3, prior, model, base, grid):
    code = Path(__file__).resolve().parent
    verify_hashes(source, stage3, code / "stage3_manifest.sha256")
    verify_archive(prior, code / "four_prior.sha256")
    endpoints = sides(model, base, grid, read(prior / "tested_values.tsv"))
    replay_sides(prior, endpoints)
    if len(endpoints) != 28 or {side_key(r) for r in endpoints if r["status"] == "Unresolved"} != check_plan():
        raise ValueError("The sealed V7 endpoint inventory differs from the four approved directions")
    baseline, = read(source / "F16_w1/baseline/best.tsv")
    loss, error, _ = exact_score(model, base)
    _, agrees = qualified(model, read(source / "F16_w1/baseline/attempts.tsv"))
    margin = float(min(model.supply(base)[0]))
    if not agrees or margin < 0 or abs(loss - float(baseline["loss"])) > 1e-6:
        raise ValueError("The unrestricted fit did not pass four-readout replay")
    write(output / "baseline_replay.tsv", [dict(status="Verified", baseline=loss, independent_error=error,
          minimum_supply=margin, independent_starts_agree=agrees, prior_directions=28)])


def all_points(output, prior):
    points = read(prior / "tested_values.tsv")
    for group in GROUPS:
        path = output / group / "calibration"
        if (path / "anchor_results.tsv").exists():
            rows = read(path / "prepared.tsv")
            results = read(path / "anchor_results.tsv")
            if [r["anchor"] for r in rows] != [r["anchor"] for r in results]:
                raise ValueError(f"The collected anchors differ from the registered group: {group}")
            points = apply_results(points, rows, results)
    return points


def candidate_generators(archive, prior, output):
    catalog = anchor_catalog(archive, prior.parent / FULL_RANGE)
    for run in (prior.parent / FOLLOWUP, prior.parent / EXPLORATION, prior, output):
        catalog.update({p.parent.name: p.parent for p in run.glob("*/*/work/*/anchors/*/generator.tsv")})
    return catalog


def prepare_one(place, spec, model_context, points, direction, catalog):
    source, _, _, _, model, base, _ = model_context
    name, parameter, side, value, total, previous = spec
    j = model.par.indices[parameter]
    natural = model.par.unpack(base)[0][model.par.slots]
    natural[j] = value
    coordinate = float(model.par.normal(natural)[j])
    if not math.isclose(native(model, base, parameter, coordinate), value, rel_tol=1e-12):
        raise ValueError(f"The fixed value cannot be represented: {name}")
    if direction["status"] != "Unresolved":
        raise ValueError(f"The direction is already resolved: {name}")
    edge = direction["excluded_coordinate"] or (0.0 if side == "Lower" else 1.0)
    lo, hi = sorted((float(direction["retained_coordinate"]), float(edge)))
    hits = [p for p in points if p["parameter"] == parameter and abs(float(p["coordinate"]) - coordinate) <= TOL]
    if previous:
        if len(hits) != 1 or hits[0]["anchor"] != previous or hits[0]["decision"] != "Inconclusive":
            raise ValueError(f"The proposed repeat is not the approved unresolved anchor: {name}")
        coord = float(hits[0]["coordinate"])
        if not math.isclose(float(hits[0]["fixed_value"]), value, rel_tol=1e-12):
            raise ValueError(f"The archived value differs from the registered repeat: {name}")
        coordinate = coord
    elif hits or not lo < coordinate < hi:
        raise ValueError(f"The new anchor already exists or lies outside its active bracket: {name}")

    folder = place / "work" / name
    anchor = folder / "anchors" / name
    namespace = f"{SEED_NAMESPACE}-{name}-{total}"
    if previous:
        original = catalog[previous]
        archived_generator(model, original, hits[0], parameter, coordinate)
        witness = (catalog["range_r011_n_O_lower"] / "null_attempts.tsv" if previous == N_ARCHIVE
                   else source / ("F16_w1/p_mis_base/point_08.tsv" if previous == P_MAIN_ARCHIVE
                                  else "F16_w1/p_mis_base/point_07.tsv"))
        verify_witness(model, original, witness)
        replay_and_seed(source, model, original, anchor, total, namespace)
        ready = True
    else:
        candidates = [p for p in points if p["parameter"] == parameter and p["anchor"] in catalog
                      and p["decision"] in {"Retained", "Excluded"}]
        nearest = [min(flank, key=lambda p: abs(float(p["coordinate"]) - coordinate))
                   for flank in ([p for p in candidates if float(p["coordinate"]) < coordinate],
                                 [p for p in candidates if float(p["coordinate"]) > coordinate]) if flank]
        starts = [load_vector(model, catalog[p["anchor"]] / "generator.tsv") for p in nearest]
        ready = prepare_anchor(model, source, anchor, parameter, value, coordinate, total=total,
                               seed_namespace=namespace, continuation_starts=starts)
    checksum = ""
    if ready:
        design, = read(anchor / "design.tsv")
        checksum = digest(anchor / "seeds.tsv")
        if (len(read(anchor / "seeds.tsv")) != total or checksum != design["seed_hash"]
                or abs(float(design["coordinate"]) - coordinate) > TOL):
            raise ValueError(f"The seed list or design differs from the approved anchor: {name}")
    row = dict(anchor=name, parameter=parameter, side=side, fixed_value=value, coordinate=coordinate,
               denominator=total, prior_anchor=previous, status="Ready" if ready else "Observed fit unresolved",
               seeds=total if ready else 0, seed_sha256=checksum)
    write(folder / "preparation.tsv", [row])
    return row


def order_conflicts(direction, points):
    """Find calibrated exclusion followed by retention farther from the estimate."""
    center = float(direction["estimate_coordinate"])
    sign = -1 if direction["side"] == "Lower" else 1
    side = [p for p in points if p["parameter"] == direction["parameter"]
            and sign * (float(p["coordinate"]) - center) > TOL]
    ordered = sorted(side, key=lambda p: abs(float(p["coordinate"]) - center))
    excluded = []
    conflicts = []
    for point in ordered:
        if point["decision"] == "Excluded":
            excluded.append(point)
        elif point["decision"] == "Retained":
            conflicts.extend(dict(parameter=direction["parameter"], side=direction["side"],
                                  earlier_excluded=older["anchor"], earlier_coordinate=older["coordinate"],
                                  later_retained=point["anchor"], later_coordinate=point["coordinate"],
                                  requested_model="Astra", requested_reasoning="xhigh",
                                  disposition="Review required before affected reserve release")
                             for older in excluded)
    return conflicts


def midpoint_choice(direction, points, maximum):
    width = direction["width"]
    if direction["status"] != "Unresolved" or not width or not RESOLUTION + TOL < float(width) <= maximum + TOL:
        return None
    lo, hi = sorted(float(direction[k]) for k in ("retained_coordinate", "excluded_coordinate"))
    midpoint = (lo + hi) / 2
    tested = [float(p["coordinate"]) for p in points if p["parameter"] == direction["parameter"]]

    def untested(x):
        return all(abs(x - old) > TOL for old in tested)

    if untested(midpoint):
        return midpoint
    # Either decisive outcome must leave both flanks within the next required resolution.
    target = RESOLUTION if hi - lo <= 2 * RESOLUTION + TOL else 2 * RESOLUTION
    left, right = max(lo + TOL, hi - target), min(hi - TOL, lo + target)
    if left > right:
        return None
    step = min(0.001, (hi - lo) / 20)
    offsets = [midpoint + sign * step / 2**power for power in range(12) for sign in (-1, 1)]
    return next((x for x in [*offsets, left, right] if left <= x <= right and untested(x)), None)


def midpoint_spec(group, model, base, direction, coordinate):
    return (f"{direction['parameter'].lower()}_upper_{group}", direction["parameter"], direction["side"],
            native(model, base, direction["parameter"], coordinate), RESERVE_PAIRS, "")


def reserve_specs(group, output, model, base, index, points):
    if group in RESERVES:
        parameter, side, maximum = RESERVES[group]
        direction = index[(parameter, side)]
        coordinate = midpoint_choice(direction, points, maximum)
        gate, = read(output / group / "reserve_gate.tsv")
        if (order_conflicts(direction, points) or coordinate is None
                or abs(float(gate["normalized_coordinate"]) - coordinate) > TOL):
            raise ValueError(f"The registered midpoint reserve gate is absent: {group}")
        return (midpoint_spec(group, model, base, direction, coordinate),)
    audit, = read(output / "p_reserve/diagnostic/quality_receipt.tsv")
    if audit["gate"] != "Passed" or order_conflicts(index[("p_mis_base", "Lower")], points):
        raise ValueError("The archived p_mis_base reserve gates did not pass")
    return (("p_mis_base_lower_7533e7_four", "p_mis_base", "Lower",
             0.0007533150951473333, RESERVE_PAIRS, P_ARCHIVE),)


def release_midpoint(root, output, group, index, points):
    parameter, side, maximum = RESERVES[group]
    direction = index[(parameter, side)]
    conflicts = order_conflicts(direction, points)
    coord = midpoint_choice(direction, points, maximum)
    if conflicts:
        write(output / group / "adjudication_required.tsv", conflicts)
        write_complete(output, group, "Astra xhigh review required for conflicting ordered calibration evidence")
    elif coord is None:
        write_complete(output, group, "Closed, outside the reserve width window, or no untested closure point")
    else:
        write(output / group / "reserve_gate.tsv", [dict(parameter=parameter, side=side, normalized_coordinate=coord,
              previous_width=direction["width"], maximum_width=maximum, status="Passed")])
        schedule(root, output, group, "calibration", "prepare")


def prepare_calibration(root, output, group, model_context):
    source, archive, stage3, prior, model, base, grid = model_context
    if group == "priority":
        preflight(output, source, stage3, prior, model, base, grid)
    if not (output / "baseline_replay.tsv").is_file():
        raise ValueError("The baseline has no verified four-readout replay")
    if group == "remaining" and not (output / "priority/calibration/pair_job.tsv").is_file():
        raise ValueError("The priority pair array has not been submitted")
    points = all_points(output, prior)
    index = {side_key(row): row for row in sides(model, base, grid, points)}
    if group in {"priority", "remaining"}:
        specs = PRIORITY if group == "priority" else REMAINING
    else:
        specs = reserve_specs(group, output, model, base, index, points)

    catalog = candidate_generators(archive, prior, output)
    place = output / group / "calibration"
    receipt = place / "prepared.tsv"
    if not receipt.exists():
        prepared = []
        for spec in specs:
            recorded = place / "work" / spec[0] / "preparation.tsv"
            prepared.append(read(recorded)[0] if recorded.exists() else
                            prepare_one(place, spec, model_context, points, index[spec[1:3]], catalog))
        write(receipt, prepared)
    prepared = read(receipt)
    if [(r["anchor"], int(r["denominator"])) for r in prepared] != [(s[0], s[4]) for s in specs]:
        raise ValueError("The preparation receipt changed after step registration")
    check_seeds(output, prior)
    tasks = make_manifest(prepared)
    dependency = ""
    if tasks:
        manifest = place / "array_task_manifest.tsv"
        if manifest.exists():
            frozen = [dict(task_id=int(r["task_id"]), anchor=r["anchor"], replicate=int(r["replicate"]))
                      for r in read(manifest)]
            if frozen != tasks:
                raise ValueError("The array task manifest changed after preparation")
        else:
            write(manifest, tasks)
        dependency = "afterany:" + schedule(root, output, group, "calibration", "pair", tasks=len(tasks))
    if group == "priority" and tasks:
        schedule(root, output, "remaining", "calibration", "prepare")
    elif group == "priority":
        for blocked in GROUPS[1:]:
            write_complete(output, blocked, "No priority generating fit passed qualification")
    schedule(root, output, group, "calibration", "collect", dependency=dependency)


def collect_calibration(root, output, group, model_context):
    source, _, _, prior, model, base, grid = model_context
    place = output / group / "calibration"
    result_file = place / "anchor_results.tsv"
    if not result_file.exists():
        template = read(prior / "tested_values.tsv")[0]
        results = []
        for row in read(place / "prepared.tsv"):
            folder = place / "work" / row["anchor"]
            result, _, _ = collect_pairs(folder, row, template)
            if row["status"] == "Ready":
                result, _ = frozen_recovery(source, folder / "anchors" / row["anchor"], result,
                                           place / "recovery" / row["anchor"])
            results.append(result)
        write(result_file, results)
    if group in ("remaining", "mu_reserve_1"):
        results = {r["anchor"]: r for r in read(result_file)}
        points = all_points(output, prior)
        current = {side_key(r): r for r in sides(model, base, grid, points)}
        if group == "remaining":
            release_midpoint(root, output, "k_reserve", current, points)
            release_midpoint(root, output, "mu_reserve_1", current, points)
            mu_job = output / "mu_reserve_1/calibration/prepare_job.tsv"
            if not mu_job.exists():
                write_complete(output, "mu_reserve_2", "The first mu_hp midpoint reserve was not released")
            conflicts = order_conflicts(current[("p_mis_base", "Lower")], points)
            if conflicts:
                write(output / "p_reserve/adjudication_required.tsv", conflicts)
                write_complete(output, "p_reserve", "Astra xhigh review required for conflicting ordered calibration evidence")
            elif results[P_ANCHOR]["decision"] == "Retained":
                schedule(root, output, "p_reserve", "diagnostic", "prepare")
            else:
                write_complete(output, "p_reserve", "The main p_mis_base anchor was not retained")
        else:
            decision, = results.values()
            if decision["decision"] in {"Retained", "Excluded"}:
                release_midpoint(root, output, "mu_reserve_2", current, points)
            else:
                write_complete(output, "mu_reserve_2", "The first mu_hp midpoint did not produce a decisive classification")
    write_complete(output, group, "All registered calibration tests collected")
    publish(output, prior, model, base, grid)


def p_archive(prior):
    return prior.parent / EXPLORATION / "remaining/calibration/work" / P_ARCHIVE / "anchors" / P_ARCHIVE


def prepare_p_diagnostic(root, output, model_context):
    _, _, _, prior, model, base, grid = model_context
    original = p_archive(prior)
    point, = (r for r in read(prior / "tested_values.tsv") if r["anchor"] == P_ARCHIVE)
    design = archived_generator(model, original, point, "p_mis_base", float(point["coordinate"]))
    ledger = {int(r["replicate"]): r for r in outcomes(original)}
    summary = summarize_draws(P_ARCHIVE, design, list(ledger.values()), total=P_AUDIT_TOTAL)
    if ([int(summary[k]) for k in ("processed", "exceedances", "unresolved", "unrun")]
            != [P_AUDIT_TOTAL, P_AUDIT_EXCEEDANCES, P_AUDIT_FAILURES, 0]
            or summary["decision"] != "Inconclusive" or any(str(summary[k]) != point[k] for k in
            ("processed", "verified", "exceedances", "unresolved", "unrun", "decision"))):
        raise ValueError("The p_mis_base diagnostic differs from the sealed 1,599-pair archive")
    manifest = []
    ineligible = []
    for rep, row in sorted(ledger.items()):
        if row["status"] != "unresolved":
            continue
        folder = original / "draws" / f"{rep:03d}"
        arms = ",".join(failed_arms(row))
        if digest(folder / "observations.tsv") != row["dataset_hash"]:
            raise ValueError(f"The archived p_mis_base observation hash changed: {rep}")
        if row["nested"] != "True" or not arms:
            ineligible.append(dict(replicate=rep, failed_arms=arms, nested=row["nested"]))
            continue
        manifest.append(dict(task_id=len(manifest) + 1, replicate=rep, dataset_hash=row["dataset_hash"],
                             pair_hash=digest(folder / "pair.tsv"), failed_arms=arms))
    if len(manifest) + len(ineligible) != P_AUDIT_FAILURES:
        raise ValueError("The diagnostic contains an unregistered number of archived failures")
    place = output / "p_reserve/diagnostic"
    if ineligible:
        write(place / "ineligible_pairs.tsv", ineligible)
    if P_AUDIT_EXCEEDANCES + len(ineligible) > P_AUDIT_LIMIT:
        write_complete(output, "p_reserve", "Ineligible archived failures prevent the quality gate from passing")
        publish(output, prior, model, base, grid)
        return
    write(place / "frozen_manifest.tsv", manifest)
    job = schedule(root, output, "p_reserve", "diagnostic", "pair", tasks=len(manifest))
    schedule(root, output, "p_reserve", "diagnostic", "collect", dependency="afterany:" + job)


def p_diagnostic_worker(root, output):
    _, _, _, prior, model, base, _ = context(root, PREVIOUS)
    place = output / "p_reserve/diagnostic"
    manifest = read(place / "frozen_manifest.tsv")
    i = int(os.environ["SLURM_ARRAY_TASK_ID"])
    if not 1 <= i <= len(manifest) or int(manifest[i - 1]["task_id"]) != i:
        raise ValueError("The array index is outside the p_mis_base engineering diagnostic manifest")
    row = manifest[i - 1]
    original = p_archive(prior)
    rep = int(row["replicate"])
    folder = original / "draws" / f"{rep:03d}"
    pair, = read(folder / "pair.tsv")
    if (digest(folder / "pair.tsv") != row["pair_hash"] or pair["dataset_hash"] != row["dataset_hash"]
            or ",".join(failed_arms(pair)) != row["failed_arms"]):
        raise ValueError("The frozen diagnostic pair failed its checksum or failed-arm check")
    design, = read(original / "design.tsv")
    x = load_vector(model, original / "generator.tsv")
    fixed = mapping(model, "p_mis_base", float(design["coordinate"]), x)
    scaling = np.array([float(r["scale"]) for r in read(original / "solver_scaling.tsv")])
    dest = place / "pairs" / f"{rep:03d}"
    receipt = dest / "recovery.tsv"
    if not receipt.exists():
        write(receipt, [recover_pair(model, folder, dest, pair, fixed, x, base, scaling)])


def collect_p_diagnostic(root, output, model_context):
    _, _, _, prior, model, base, grid = model_context
    place = output / "p_reserve/diagnostic"
    design, = read(p_archive(prior) / "design.tsv")
    rows = []
    for entry in read(place / "frozen_manifest.tsv"):
        receipt = place / "pairs" / f'{int(entry["replicate"]):03d}' / "recovery.tsv"
        row = read(receipt)[0] if receipt.exists() else {}
        if row and row["dataset_hash"] != entry["dataset_hash"]:
            raise ValueError("Recovered pair disagrees with the sealed diagnostic manifest")
        verified = row.get("status") == "verified" and row.get("nested") == "True"
        disposition = "Unresolved"
        if verified:
            disposition = "Exceedance" if float(row["statistic"]) >= float(design["observed_rise"]) else "Nonexceedance"
        rows.append(dict(entry, disposition=disposition, new_starts=row.get("recovery_starts", 0),
                         cpu_seconds=row.get("recovery_cpu_seconds", 0)))
    ineligible = place / "ineligible_pairs.tsv"
    ineligible_count = len(read(ineligible)) if ineligible.exists() else 0
    if len(rows) + ineligible_count != P_AUDIT_FAILURES:
        raise ValueError("The frozen audit manifest has changed")
    exceeds, unresolved, passed = p_audit_gate(rows, ineligible_count)
    write(place / "quality_results.tsv", rows)
    write(place / "quality_receipt.tsv", [dict(gate="Passed" if passed else "Not passed", frozen_pairs_reviewed=len(rows),
          original_pairs=P_AUDIT_TOTAL, verified_exceedances=exceeds, unresolved=unresolved,
          ineligible=ineligible_count, upper_count=exceeds + unresolved, limit=P_AUDIT_LIMIT,
          original_decision="Inconclusive",
          scope="Engineering gate only", new_pairs=0)])
    points = all_points(output, prior)
    direction = next(r for r in sides(model, base, grid, points) if side_key(r) == ("p_mis_base", "Lower"))
    conflicts = order_conflicts(direction, points)
    if conflicts:
        write(output / "p_reserve/adjudication_required.tsv", conflicts)
        write_complete(output, "p_reserve", "Astra xhigh review required for conflicting ordered calibration evidence")
        publish(output, prior, model, base, grid)
    elif passed:
        schedule(root, output, "p_reserve", "calibration", "prepare")
    else:
        write_complete(output, "p_reserve", "The frozen-sample upper exceedance count remained above 69")
        publish(output, prior, model, base, grid)


def publish(output, prior, model, base, grid):
    with (output / ".publish.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (output / "run_receipt.tsv").exists() or not all((output / g / "complete.tsv").exists() for g in GROUPS):
            return
        check_seeds(output, prior)
        points = all_points(output, prior)
        endpoints = sides(model, base, grid, points)
        previous = {side_key(row): row for row in read(prior / "direction_evidence.tsv")}
        results = [r for p in sorted(output.glob("*/calibration/anchor_results.tsv")) for r in read(p)]
        anchor_sides = {r["anchor"]: side_key(r) for p in output.glob("*/calibration/prepared.tsv") for r in read(p)}
        evidence = []
        conflicts = []
        targets = check_plan()
        reserves = {("k_o_mis", "Upper"): ("k_reserve",), ("p_mis_base", "Lower"): ("p_reserve",),
                    ("mu_hp", "Upper"): ("mu_reserve_1", "mu_reserve_2")}
        for row in endpoints:
            key = side_key(row)
            old = previous[key]
            if key not in targets:
                evidence.append(old)
                continue
            ordered = order_conflicts(row, points)
            conflicts.extend(ordered)
            reviewed = [r for r in results if anchor_sides[r["anchor"]] == key]
            if ordered:
                row = dict(row, status="Unresolved", reason="Astra xhigh review required for conflicting ordered calibration evidence")
            reason = row["reason"]
            if row["status"] == "Unresolved":
                anchors = "; ".join(f'{r["fixed_value"]}: {r["decision"]}' for r in reviewed)
                stops = [read(output / name / "complete.tsv")[0]["reason"] for name in reserves.get(key, ())]
                reason = ". ".join([reason, anchors, *stops]) if anchors else reason
            evidence.append(dict(row, previous_status=old["status"], previous_retained=old["retained"],
                                 previous_excluded=old["excluded"], previous_width=old["width"],
                                 followup_anchors=" ".join(r["anchor"] for r in reviewed),
                                 range_disposition=row["status"], range_stop_reason=reason))
        if conflicts:
            write(output / "adjudication_required.tsv", conflicts)
        original_points = {r["anchor"]: r for r in read(prior / "tested_values.tsv")}
        archived = [dict(original_points[r["prior_anchor"]], repeat_anchor=r["anchor"])
                    for p in sorted(output.glob("*/calibration/prepared.tsv"))
                    for r in read(p) if r["prior_anchor"]]
        if archived:
            write(output / "archived_anchor_results.tsv", archived)
        write(output / "anchor_results.tsv", results)
        write(output / "tested_values.tsv", points)
        write(output / "endpoint_status.tsv", endpoints)
        write(output / "direction_evidence.tsv", evidence)
        ranges_table(output, evidence)
        scheduled = sum(int(read(p)[0]["tasks"]) for p in output.glob("*/calibration/pair_job.tsv"))
        registered = sum(int(r["denominator"]) for p in output.glob("*/calibration/prepared.tsv")
                         for r in read(p) if r["status"] == "Ready")
        if scheduled != registered or scheduled > MAX_PAIRS:
            raise ValueError("Slurm submissions differ from the approved pair inventory")
        quality = output / "p_reserve/diagnostic/quality_results.tsv"
        technical = read(quality) if quality.exists() else []
        write(output / "run_receipt.tsv", [dict(status="Complete", parameters=14, directions=28,
              unresolved_directions=sum(r["status"] == "Unresolved" for r in evidence),
              order_conflicts=len(conflicts),
              scheduled_pairs=scheduled, verified_pairs=sum(int(r["verified"]) for r in results),
              processed_pairs=sum(int(r["processed"]) for r in results),
              pair_and_recovery_core_hours=sum(float(r["core_hours"]) for r in results),
              p_mis_base_frozen_audit_pairs=len(technical),
              p_mis_base_frozen_audit_core_hours=sum(float(r["cpu_seconds"]) for r in technical) / 3600,
              anchor_count=len(results),
              condition="V7 four readouts with 16 fixed flow samples and strict donor inheritance")])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("group", choices=GROUPS)
    parser.add_argument("stage", choices=("calibration", "diagnostic"))
    parser.add_argument("action", choices=("prepare", "pair", "collect"))
    args = parser.parse_args()
    root, output, group, stage, action = args.root, args.output, args.group, args.stage, args.action
    if stage == "diagnostic" and group != "p_reserve":
        raise ValueError("Only the p_mis_base reserve has a frozen-pair diagnostic")
    if action == "pair":
        if stage == "diagnostic":
            p_diagnostic_worker(root, output)
        else:
            worker(root, output, group, stage)
        return
    (output / group).mkdir(parents=True, exist_ok=True)
    (output / "logs").mkdir(exist_ok=True)
    with (output / group / ".controller.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        info = context(root, PREVIOUS)
        if stage == "diagnostic":
            if action == "prepare":
                prepare_p_diagnostic(root, output, info)
            else:
                collect_p_diagnostic(root, output, info)
        elif action == "prepare":
            prepare_calibration(root, output, group, info)
        else:
            collect_calibration(root, output, group, info)


if __name__ == "__main__":
    main()

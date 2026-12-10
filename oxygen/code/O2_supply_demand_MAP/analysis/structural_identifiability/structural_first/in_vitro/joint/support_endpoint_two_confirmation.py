"""Confirm the two open V7 directions with independent RED calibration and frozen recovery."""

import argparse
import fcntl
import math
import os
from pathlib import Path

import numpy as np

from records import digest, read, write
from support_alpha_recovery import verify_hashes
from support_bootstrap import (exact_score, initialize, load_vector, mapping, outcomes, prepare_anchor,
                               qualified, summarize_draws, task)
from support_endpoint_confirmation import archived_generator, verify_witness, write_complete
from support_endpoint_followup import audit_seeds, context, submit
from support_endpoint_four_confirmation import EXPLORATION, FOLLOWUP, FULL_RANGE, midpoint_choice, order_conflicts
from support_endpoints import RESOLUTION, TOL, native
from support_full_range import anchor_catalog, apply_results, ranges_table, replay_and_seed, stage_paths
from support_o2_crit_array import FAILURE_STATES, FAILURE_STOP, collect_pairs
from support_p_misseg_frozen_recovery import verify_archive
from support_priority_recovery import failed_arms, recover_pair, still_possible
from support_priority_recovery_stage2 import side_key, sides
from support_priority_recovery_stage3 import replay_sides


PREVIOUS = "20261204_v7_four_direction_confirmation_01"
CONFIRMATION = "20261204_v7_endpoint_confirmation_01"
K = ("k_o_mis", "Upper")
P = ("p_mis_base", "Lower")
K_ARCHIVE = "range_r008_k_o_mis_upper"
K_MAIN = "k_o_mis_upper_28739_two"
P_LIMIT = 0.074074074075
RESERVE = 12799
MAIN = (
    (K_MAIN, *K, 2.8739313395284984e-5, 25599, K_ARCHIVE),
    ("p_mis_base_lower_10327_two", *P, 0.001032703286395834, RESERVE, ""),
    ("p_mis_base_lower_14157_two", *P, 0.0014157104837042654, RESERVE, ""),
)
K_TRISECTIONS = (2.666101966390008e-5, 3.05472697345688e-5)
GROUPS = ("main", "k_first", "k_closure", "p_first", "p_closure")
TARGETS = {K, P}
MAX_PAIRS = 127991
SEED_NAMESPACE = "20261205-v7-two-direction-confirmation-v1"
RESULT_KEYS = ("verified", "unresolved", "unrun", "exceedances", "decision")


def schedule(root, output, group, stage, action, **kwargs):
    return submit(root, output, group, stage, action, entrypoint=__file__, job_prefix="v7-two", **kwargs)


def check_plan():
    if (sum(r[4] for r in MAIN), MAIN[0][4] + 3 * RESERVE, 5 * RESERVE, sum(r[4] for r in MAIN) + 6 * RESERVE
            ) != (51197, 63996, 63995, MAX_PAIRS):
        raise ValueError("The calibration denominators differ from the approved plan")


def check_seeds(output, prior):
    history = (CONFIRMATION, EXPLORATION, FOLLOWUP, FULL_RANGE)
    audit_seeds(output, prior, older=tuple(prior.parent / run for run in history), max_pairs=MAX_PAIRS)


def preflight(output, source, stage3, prior, model, base, grid):
    code = Path(__file__).resolve().parent
    verify_hashes(source, stage3, code / "stage3_manifest.sha256")
    verify_archive(prior, code / "two_prior.sha256")
    check_plan()
    endpoints = sides(model, base, grid, read(prior / "tested_values.tsv"))
    replay_sides(prior, endpoints)
    if len(endpoints) != 28 or {side_key(r) for r in endpoints if r["status"] == "Unresolved"} != TARGETS:
        raise ValueError("The sealed V7 inventory differs from the two approved directions")
    baseline, = read(source / "F16_w1/baseline/best.tsv")
    loss, error, _ = exact_score(model, base)
    _, agrees = qualified(model, read(source / "F16_w1/baseline/attempts.tsv"))
    margin = float(min(model.supply(base)[0]))
    if not agrees or margin < 0 or abs(loss - float(baseline["loss"])) > 1e-6:
        raise ValueError("The unrestricted fit failed the four-readout replay")
    write(output / "baseline_replay.tsv", [dict(status="Verified", baseline=loss, independent_error=error,
          minimum_supply=margin, independent_starts_agree=agrees, prior_directions=28)])


def all_points(output, prior):
    points = read(prior / "tested_values.tsv")
    for group in GROUPS:
        place = output / group / "calibration"
        if (place / "anchor_results.tsv").exists():
            rows = read(place / "prepared.tsv")
            results = read(place / "anchor_results.tsv")
            if [r["anchor"] for r in rows] != [r["anchor"] for r in results]:
                raise ValueError(f"The collected anchors differ from the registered group: {group}")
            points = apply_results(points, rows, results)
    return points


def candidate_generators(archive, prior, output):
    catalog = anchor_catalog(archive, prior.parent / FULL_RANGE)
    for run in (prior.parent / FOLLOWUP, prior.parent / EXPLORATION, prior.parent / CONFIRMATION, prior, output):
        catalog.update({p.parent.name: p.parent for p in run.glob("*/*/work/*/anchors/*/generator.tsv")})
    return catalog


def coordinate_for(model, base, parameter, value):
    j = model.par.indices[parameter]
    natural = model.par.unpack(base)[0][model.par.slots]
    natural[j] = value
    coordinate = float(model.par.normal(natural)[j])
    if not math.isclose(native(model, base, parameter, coordinate), value, rel_tol=1e-12):
        raise ValueError(f"The fixed value cannot be represented: {parameter}={value:.17g}")
    return coordinate


def prepare_one(place, spec, info, points, direction, catalog):
    source, _, _, _, model, base, _ = info
    name, parameter, side, value, total, previous = spec
    coordinate = coordinate_for(model, base, parameter, value)
    hits = [p for p in points if p["parameter"] == parameter and abs(float(p["coordinate"]) - coordinate) <= TOL]
    folder = place / "work" / name
    anchor = folder / "anchors" / name
    namespace = f"{SEED_NAMESPACE}-{name}-{total}"
    if direction["status"] != "Unresolved":
        raise ValueError(f"The direction has already closed: {name}")
    if previous:
        if len(hits) != 1 or hits[0]["anchor"] != K_ARCHIVE or hits[0]["decision"] != "Inconclusive":
            raise ValueError("The archived k_o_mis repeat differs from the registered unresolved anchor")
        coordinate = float(hits[0]["coordinate"])
        original = catalog[K_ARCHIVE]
        archived_generator(model, original, hits[0], parameter, coordinate)
        verify_witness(model, original, catalog["range_r002_k_o_mis_upper"] / "null_attempts.tsv")
        try:
            replay_and_seed(source, model, original, anchor, total, namespace)
        except ValueError as error:
            if "generating fit failed replay" not in str(error):
                raise
            ready = False
        else:
            ready = True
    else:
        lo, hi = bracket(direction)
        if hits or not lo < coordinate < hi:
            raise ValueError(f"The new anchor duplicates a prior calibration or lies outside its bracket: {name}")
        neighbors = [p for p in points if p["parameter"] == parameter and p["anchor"] in catalog
                     and p["decision"] in {"Retained", "Excluded"}]
        nearest = [min(flank, key=lambda p: abs(float(p["coordinate"]) - coordinate))
                   for flank in ([p for p in neighbors if float(p["coordinate"]) < coordinate],
                                 [p for p in neighbors if float(p["coordinate"]) > coordinate]) if flank]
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


def bracket(direction):
    return sorted(float(direction[k]) for k in ("retained_coordinate", "excluded_coordinate"))


def trisections(direction):
    low, high = bracket(direction)
    return low + (high - low) / 3, high - (high - low) / 3


def decisive(row):
    return row["decision"] in {"Retained", "Excluded"}


def reserve_mode(target, group, direction, main, stage=None):
    if direction["status"] != "Unresolved" or not direction["width"]:
        return "Stop"
    width = float(direction["width"])
    if width <= RESOLUTION + TOL:
        return "Stop"
    if group.endswith("_closure"):
        unchanged = width >= float(stage["previous_width"]) - TOL
        return ("Closure" if stage["mode"] == "Trisections" and not unchanged
                and RESOLUTION + TOL < width <= 2 * RESOLUTION + TOL else "Stop")
    if target == K:
        result, = main
        if decisive(result) and width <= 2 * RESOLUTION + TOL:
            return "Closure"
        return "Trisections" if result["decision"] == "Inconclusive" else "Stop"
    if not any(decisive(row) for row in main):
        return "Stop"
    if width <= 2 * RESOLUTION + TOL:
        return "Closure"
    return "Trisections" if width <= P_LIMIT + TOL else "Stop"


def release(root, output, group, target, direction, points, model, base, *, main=(), stage=None):
    if (output / group / "complete.tsv").exists():
        return False
    conflicts = order_conflicts(direction, points)
    if conflicts:
        write(output / group / "adjudication_required.tsv", conflicts)
        write_complete(output, group, "Astra xhigh review required for conflicting calibrated point order")
        return False
    mode = reserve_mode(target, group, direction, main, stage)
    if mode == "Closure":
        midpoint = midpoint_choice(direction, points, 2 * RESOLUTION)
        values = [native(model, base, target[0], midpoint)] if midpoint is not None else []
    elif mode == "Trisections":
        values = list(K_TRISECTIONS if target == K else
                      (native(model, base, target[0], coordinate) for coordinate in trisections(direction)))
        coordinates = [coordinate_for(model, base, target[0], value) for value in values]
        lo, hi = bracket(direction)
        tested = [float(p["coordinate"]) for p in points if p["parameter"] == target[0]]
        if any(not lo < c < hi or any(abs(c - old) <= TOL for old in tested) for c in coordinates):
            values = []
    else:
        values = []
    if not values:
        write_complete(output, group, "Closed, no decisive prerequisite or shrinkage, or no eligible untested anchor")
        return False
    rows = [dict(anchor=f"{target[0]}_{group}_{i}", parameter=target[0], side=target[1], fixed_value=value,
                 denominator=RESERVE, mode=mode, previous_width=direction["width"]) for i, value in enumerate(values, 1)]
    path = output / group / "reserve_gate.tsv"
    if path.exists():
        if read(path) != [{key: str(value) for key, value in row.items()} for row in rows]:
            raise ValueError(f"The frozen reserve gate changed: {group}")
    else:
        write(path, rows)
    schedule(root, output, group, "calibration", "prepare")
    return True


def prepare_calibration(root, output, group, info):
    source, archive, stage3, prior, model, base, grid = info
    if group == "main":
        preflight(output, source, stage3, prior, model, base, grid)
        specs = MAIN
    else:
        specs = [(r["anchor"], r["parameter"], r["side"], float(r["fixed_value"]), int(r["denominator"]), "")
                 for r in read(output / group / "reserve_gate.tsv")]
    points = all_points(output, prior)
    index = {side_key(row): row for row in sides(model, base, grid, points)}
    catalog = candidate_generators(archive, prior, output)
    place = output / group / "calibration"
    receipt = place / "prepared.tsv"
    if not receipt.exists():
        rows = []
        for spec in specs:
            recorded = place / "work" / spec[0] / "preparation.tsv"
            rows.append(read(recorded)[0] if recorded.exists() else
                        prepare_one(place, spec, info, points, index[spec[1:3]], catalog))
        write(receipt, rows)
    rows = read(receipt)
    if [(r["anchor"], int(r["denominator"])) for r in rows] != [(s[0], s[4]) for s in specs]:
        raise ValueError("The preparation receipt differs from the registered anchors")
    check_seeds(output, prior)
    manifest = make_manifest(rows)
    dependency = ""
    if manifest:
        write(place / "array_task_manifest.tsv", manifest)
        dependency = "afterany:" + schedule(root, output, group, "calibration", "pair", tasks=len(manifest))
    schedule(root, output, group, "calibration", "collect", dependency=dependency)


def array_slots(rows):
    ready = [(row, int(row["denominator"])) for row in rows if row["status"] == "Ready"]
    if not ready:
        return (), 0, ()
    shortest = min(size for _, size in ready)
    quota = [(row, size, max(1, (size + shortest // 2) // shortest)) for row, size in ready]
    slots = [(row, offset, stride) for offset in range(max(entry[2] for entry in quota))
             for row, _, stride in quota if offset < stride]
    cycles = min(size // stride for _, size, stride in quota)
    extra = [(row, i) for row, size, stride in quota for i in range(cycles * stride + 1, size + 1)]
    return slots, cycles, extra


def assignment(slots, index):
    pattern, cycles, extra = slots
    if not 1 <= index <= len(pattern) * cycles + len(extra):
        raise ValueError("The array index lies outside the registered anchors")
    period, position = divmod(index - 1, len(pattern))
    if period >= cycles:
        return extra[index - len(pattern) * cycles - 1]
    row, offset, stride = pattern[position]
    return row, period * stride + offset + 1


def make_manifest(rows):
    slots = array_slots(rows)
    pattern, cycles, extra = slots
    return [dict(task_id=index, anchor=row["anchor"], replicate=rep)
            for index in range(1, len(pattern) * cycles + len(extra) + 1)
            for row, rep in [assignment(slots, index)]]


def warning(folder, state):
    if state not in FAILURE_STATES:
        return
    parent = folder.parent
    if (parent / ".warned").exists():
        return
    with (parent / ".warning.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (parent / ".warned").exists():
            return
        (folder / "failed").touch()
        count = sum(1 for _ in parent.glob("*/failed"))
        if count >= FAILURE_STOP:
            (parent / ".warned").touch()
            print(f"Warning: {count} unresolved or technical pairs; admissions continue", flush=True)


def pair_worker(root, output, group):
    place = output / group / "calibration"
    row, rep = assignment(array_slots(read(place / "prepared.tsv")), int(os.environ["SLURM_ARRAY_TASK_ID"]))
    folder = place / "work" / row["anchor"]
    admission = folder / "admissions" / f"{rep:05d}"
    admission.mkdir(parents=True)
    receipt = admission / "state.tsv"
    recorded = dict(replicate=rep, job_id=os.environ.get("SLURM_JOB_ID", ""), failures_before_admission="",
                    state="admitted")
    write(receipt, [recorded])
    try:
        source = stage_paths(root)[0]
        anchor = folder / "anchors" / row["anchor"]
        if digest(anchor / "seeds.tsv") != row["seed_sha256"]:
            raise ValueError("The seed list differs from its preparation receipt")
        initialize(source)
        result = task((source, anchor, rep))
    except Exception:
        write(receipt, [dict(recorded, state="technical_failure")])
        warning(admission, "technical_failure")
        raise
    write(receipt, [dict(recorded, state=result["status"])])
    warning(admission, result["status"])
    print(f"Pair {rep}: {result['status']}, {float(result['cpu_seconds']):.2f} CPU seconds", flush=True)


def recoverable(anchor, result):
    total = int(result["processed"]) + int(result["unrun"])
    if result["decision"] != "Inconclusive" or int(result["unrun"]) or not int(result["unresolved"]):
        return []
    draws = outcomes(anchor)
    if len(draws) != total:
        return []
    ledger = {int(r["replicate"]): r for r in draws}
    if set(ledger) != set(range(1, total + 1)):
        raise ValueError(f"Inconsistent calibration pair indices for {anchor.name}")
    eligible = {rep for rep, row in ledger.items() if row["status"] == "unresolved"
                and row["nested"] == "True" and failed_arms(row)}
    design, = read(anchor / "design.tsv")
    if not still_possible(anchor.name, design, ledger, eligible, total=total):
        return []
    entries = []
    for rep in sorted(eligible):
        pair = ledger[rep]
        folder = anchor / "draws" / f"{rep:03d}"
        if digest(folder / "observations.tsv") != pair["dataset_hash"]:
            raise ValueError(f"Frozen dataset changed before recovery: {anchor.name}/{rep}")
        entries.append(dict(anchor=anchor.name, replicate=rep, dataset_hash=pair["dataset_hash"],
                            pair_hash=digest(folder / "pair.tsv"), failed_arms=",".join(failed_arms(pair))))
    return entries


def collect_calibration(root, output, group, info):
    _, _, _, prior, _, _, _ = info
    place = output / group / "calibration"
    preliminary = place / "preliminary.tsv"
    recovery = output / group / "recovery"
    manifest = recovery / "array_task_manifest.tsv"
    if not preliminary.exists():
        before = []
        pending = []
        template = read(prior / "tested_values.tsv")[0]
        for row in read(place / "prepared.tsv"):
            folder = place / "work" / row["anchor"]
            admission = [read(path)[0] for path in sorted(folder.glob("admissions/*/state.tsv"))]
            if admission:
                write(folder / "admission.tsv", admission)
            result, _, _ = collect_pairs(folder, row, template)
            before.append(result)
            if row["status"] == "Ready":
                pending.extend(recoverable(folder / "anchors" / row["anchor"], result))
        if pending:
            write(manifest, [dict(task_id=i, **row) for i, row in enumerate(pending, 1)])
        write(preliminary, before)
    if manifest.exists():
        pair_job = schedule(root, output, group, "recovery", "pair", tasks=len(read(manifest)))
        schedule(root, output, group, "recovery", "finalize", dependency="afterany:" + pair_job)
    else:
        finalize(root, output, group, info)


def recovery_worker(root, output, group):
    source, _, _, _, model, base, _ = context(root, PREVIOUS)
    place = output / group
    manifest = read(place / "recovery/array_task_manifest.tsv")
    index = int(os.environ["SLURM_ARRAY_TASK_ID"])
    if not 1 <= index <= len(manifest) or int(manifest[index - 1]["task_id"]) != index:
        raise ValueError("The recovery array index is outside the frozen manifest")
    entry = manifest[index - 1]
    name, rep = entry["anchor"], int(entry["replicate"])
    original = place / "calibration/work" / name / "anchors" / name
    folder = original / "draws" / f"{rep:03d}"
    pair, = read(folder / "pair.tsv")
    if (digest(folder / "pair.tsv") != entry["pair_hash"] or pair["dataset_hash"] != entry["dataset_hash"]
            or ",".join(failed_arms(pair)) != entry["failed_arms"]):
        raise ValueError("The frozen pair checksum or failed-arm receipt changed")
    design, = read(original / "design.tsv")
    if digest(original / "generator.tsv") != design["generator_hash"]:
        raise ValueError("The frozen recovery generator checksum changed")
    center = load_vector(model, original / "generator.tsv")
    fixed = mapping(model, design["parameter"], float(design["coordinate"]), center)
    scales = np.array([float(r["scale"]) for r in read(original / "solver_scaling.tsv")])
    dest = place / "recovery/pairs" / name / f"{rep:03d}"
    dest.mkdir(parents=True)
    result = recover_pair(model, folder, dest, pair, fixed, center, base, scales)
    write(dest / "recovery.tsv", [result])


def reduce_recovery(rows, result, group_path, entries):
    ledger = {int(r["replicate"]): r for r in rows}
    cpu = 0.0
    receipts = []
    for entry in entries:
        rep = int(entry["replicate"])
        previous = ledger[rep]
        path = group_path / "recovery/pairs" / entry["anchor"] / f"{rep:03d}" / "recovery.tsv"
        disposition = "Missing"
        if path.exists():
            recovered, = read(path)
            if (int(recovered["replicate"]) != rep or recovered["dataset_hash"] != previous["dataset_hash"]
                    or recovered["flow_hash"] != previous["flow_hash"]):
                raise ValueError("The recovered pair is not bound to its frozen draw")
            ledger[rep] = recovered
            cpu += float(recovered["recovery_cpu_seconds"])
            disposition = recovered["status"]
        receipts.append(dict(entry, disposition=disposition))
    total = int(result["processed"]) + int(result["unrun"])
    design_keys = ("parameter", "fixed_value", "coordinate", "nflow", "weight", "observed_baseline",
                   "observed_restricted", "observed_rise", "flow_hash", "score_error", "generator_hash", "seed_hash")
    design = {key: result[key] for key in design_keys}
    before = summarize_draws(result["anchor"], design, rows, total=total)
    if any(str(before[k]) != result[k] for k in RESULT_KEYS):
        raise ValueError("The original pair ledger no longer agrees with the sealed pre-recovery result")
    revised = summarize_draws(result["anchor"], design, list(ledger.values()), total=total)
    revised["core_hours"] += cpu / 3600
    # Use the same field order as preliminary and non-recovered rows.
    return {key: revised[key] for key in result}, receipts


def finalize(root, output, group, info):
    _, _, _, prior, model, base, grid = info
    group_path = output / group
    place = group_path / "calibration"
    result_path = place / "anchor_results.tsv"
    if not result_path.exists():
        rows = read(place / "preliminary.tsv")
        manifest = group_path / "recovery/array_task_manifest.tsv"
        entries = read(manifest) if manifest.exists() else []
        results, receipts = [], []
        for row in rows:
            selected = [entry for entry in entries if entry["anchor"] == row["anchor"]]
            if selected:
                folder = place / "work" / row["anchor"] / "anchors" / row["anchor"]
                row, audit = reduce_recovery(outcomes(folder), row, group_path, selected)
                receipts.extend(audit)
                write(folder / "calibration.tsv", [row])
            results.append(row)
        if receipts:
            write(group_path / "recovery/recovery_outcomes.tsv", receipts)
        write(result_path, results)
    points = all_points(output, prior)
    current = {side_key(row): row for row in sides(model, base, grid, points)}
    if group == "main":
        results = read(result_path)
        for prefix, target in (("k", K), ("p", P)):
            decisions = [row for row in results if row["parameter"] == target[0]]
            if not release(root, output, f"{prefix}_first", target, current[target], points, model, base, main=decisions):
                write_complete(output, f"{prefix}_closure", "The first reserve was not released")
    elif group in {"k_first", "p_first"}:
        prefix = group[0]
        target = K if prefix == "k" else P
        gate = read(group_path / "reserve_gate.tsv")[0]
        release(root, output, f"{prefix}_closure", target, current[target], points, model, base, stage=gate)
    write_complete(output, group, "All available registered calibration results collected")
    publish(output, prior, model, base, grid)


def publish(output, prior, model, base, grid):
    with (output / ".publish.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (output / "run_receipt.tsv").exists() or not all((output / g / "complete.tsv").exists() for g in GROUPS):
            return
        check_seeds(output, prior)
        points = all_points(output, prior)
        endpoints = sides(model, base, grid, points)
        old = {side_key(row): row for row in read(prior / "direction_evidence.tsv")}
        results = [r for p in sorted(output.glob("*/calibration/anchor_results.tsv")) for r in read(p)]
        prepared = [r for p in sorted(output.glob("*/calibration/prepared.tsv")) for r in read(p)]
        anchor_side = {row["anchor"]: side_key(row) for row in prepared}
        evidence, conflicts = [], []
        for row in endpoints:
            key = side_key(row)
            previous = old[key]
            if key not in TARGETS:
                evidence.append(previous)
                continue
            conflict = order_conflicts(row, points)
            conflicts.extend(conflict)
            if conflict:
                row = dict(row, status="Unresolved", reason="Astra xhigh review required for conflicting calibrated point order")
            reviewed = [r for r in results if anchor_side[r["anchor"]] == key]
            reason = row["reason"]
            if row["status"] == "Unresolved":
                prefix = "k" if key == K else "p"
                stops = [read(output / (prefix + stage) / "complete.tsv")[0]["reason"] for stage in ("_first", "_closure")]
                reason = ". ".join([reason, "; ".join(f'{r["fixed_value"]}: {r["decision"]}' for r in reviewed), *stops])
            evidence.append(dict(row, previous_status=previous["status"], previous_retained=previous["retained"],
                                 previous_excluded=previous["excluded"], previous_width=previous["width"],
                                 followup_anchors=" ".join(r["anchor"] for r in reviewed),
                                 range_disposition=row["status"], range_stop_reason=reason))
        planned = [r for r in prepared if r["status"] == "Ready"]
        scheduled = sum(int(read(p)[0]["tasks"]) for p in output.glob("*/calibration/pair_job.tsv"))
        k_count = sum(int(r["denominator"]) for r in planned if side_key(r) == K)
        p_count = sum(int(r["denominator"]) for r in planned if side_key(r) == P)
        if scheduled != k_count + p_count or scheduled > MAX_PAIRS or k_count > 63996 or p_count > 63995:
            raise ValueError("Slurm submissions exceed or disagree with the registered denominators")
        if conflicts:
            write(output / "adjudication_required.tsv", conflicts)
        archive = {r["anchor"]: r for r in read(prior / "tested_values.tsv")}
        write(output / "archived_anchor_results.tsv",
              [dict(archive[r["prior_anchor"]], repeat_anchor=r["anchor"]) for r in prepared if r["prior_anchor"]])
        write(output / "anchor_results.tsv", results)
        write(output / "tested_values.tsv", points)
        write(output / "endpoint_status.tsv", endpoints)
        write(output / "direction_evidence.tsv", evidence)
        ranges_table(output, evidence)
        recovery_tasks = sum(int(read(p)[0]["tasks"]) for p in output.glob("*/recovery/pair_job.tsv"))
        write(output / "run_receipt.tsv", [dict(status="Complete", parameters=14, directions=28,
              unresolved_directions=sum(r["status"] == "Unresolved" for r in evidence),
              order_conflicts=len(conflicts), scheduled_pairs=scheduled, k_new_pairs=k_count, p_new_pairs=p_count,
              verified_pairs=sum(int(r["verified"]) for r in results), processed_pairs=sum(int(r["processed"]) for r in results),
              same_draw_recovery_tasks=recovery_tasks, anchor_count=len(results),
              pair_and_recovery_core_hours=sum(float(r["core_hours"]) for r in results),
              condition="V7 four readouts, 16 fixed flow samples, and strict donor inheritance")])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("group", choices=GROUPS)
    parser.add_argument("stage", choices=("calibration", "recovery"))
    parser.add_argument("action", choices=("prepare", "pair", "collect", "finalize"))
    args = parser.parse_args()
    root, output, group, stage, action = args.root, args.output, args.group, args.stage, args.action
    if action == "pair":
        (recovery_worker if stage == "recovery" else pair_worker)(root, output, group)
        return
    actions = {("calibration", "prepare"): prepare_calibration, ("calibration", "collect"): collect_calibration,
               ("recovery", "finalize"): finalize}
    if (stage, action) not in actions:
        parser.error("The requested action does not match its stage")
    (output / group).mkdir(parents=True, exist_ok=True)
    (output / "logs").mkdir(exist_ok=True)
    with (output / group / ".controller.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        actions[(stage, action)](root, output, group, context(root, PREVIOUS))


if __name__ == "__main__":
    main()

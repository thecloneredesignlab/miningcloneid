"""Recover one archived upper bracket and calibrate one new V7 anchor on RED."""

import argparse
import fcntl
from pathlib import Path
from time import process_time

from records import digest, read, write
from support_bootstrap import (
    TOTAL, WAVE, execute, load_vector, open_culture, prepare_anchor, seed_manifest,
    summary, wave_gate,
)
from support_endpoints import TOL, native
from support_priority_recovery import MAX_STARTS_PER_ARM, preflight, process_anchor
from support_priority_recovery_stage2 import SIDE_KEYS, side_key, sides


RECOVERY = "b019_1_buffer_n_exp"
NEW_ANCHOR = "stage3_alpha_o2_upper"
PARAMETER = "alpha_o2"
COORDINATE = 1 / 96
APPROVED = ((RECOVERY, 6, 6),)
REVIEWED_SIDES = {("buffer_n_exp", "Upper"): RECOVERY, (PARAMETER, "Upper"): NEW_ANCHOR}
V7_CPU_HOURS = 28.0


def inputs(source, archive, previous, output):
    (receipt,) = read(previous / "run_receipt.tsv")
    if receipt["status"] != "Complete" or receipt["directions_reviewed"] != "20":
        raise ValueError("The second-stage ledger must be complete")
    points = read(previous / "tested_values.tsv")
    tested = {r["anchor"]: r for r in points}
    hashes = preflight(archive, output, tested, approved=APPROVED)
    approved = read(output / "approved_pairs.tsv")
    if any(r["failed_arms"] != "restricted" for r in approved):
        raise ValueError("Only the six archived restricted failures are eligible for recovery")
    for row in read(previous / "input_receipt.tsv"):
        path = source.parent / row["source"]
        if digest(path) != row["sha256"]:
            raise ValueError(f"Stage-two input changed: {row['source']}")
    for path in [
        *sorted((source / "inputs").glob("*.tsv")),
        *sorted((source / "build").glob("flow_mass*")),
        source / "build/culture.dylib",
        source / "F16_w1/baseline/best.tsv",
        source / "F16_w1/profile_summary.tsv",
        *[previous / f for f in ("run_receipt.tsv", "tested_values.tsv", "endpoint_status.tsv",
                                 "direction_evidence.tsv", "input_receipt.tsv")],
    ]:
        hashes[path] = digest(path)
    return points, tested, hashes


def replay_sides(previous, current):
    sealed = {side_key(r): r for r in read(previous / "endpoint_status.tsv")}
    for row in current:
        old = sealed[side_key(row)]
        if any(row[k] != old[k] for k in ("status", "reason")):
            raise ValueError("Stage-two endpoint status did not replay")
        for key in ("retained_coordinate", "excluded_coordinate", "width"):
            if (row[key] == "") != (old[key] == "") or (
                old[key] and abs(float(row[key]) - float(old[key])) > 1e-12
            ):
                raise ValueError("Stage-two endpoint coordinates did not replay")


def calibrate(model, source, archive, output, old_points, base, bracket, prior_hours, *,
              anchor_name=NEW_ANCHOR, parameter=PARAMETER, coordinate=COORDINATE,
              additional_seed_paths=(), workers=4):
    begin = process_time()
    anchor = output / "anchors" / anchor_name
    left, right = sorted(float(bracket[k]) for k in ("retained_coordinate", "excluded_coordinate"))
    if not left < coordinate < right:
        raise ValueError("The authorized coordinate is outside the bracket")
    if any(r["parameter"] == parameter and abs(float(r["coordinate"]) - coordinate) <= TOL
           for r in old_points):
        raise ValueError("The authorized anchor was already tested")
    value = native(model, base, parameter, coordinate)
    seeds = seed_manifest(parameter, coordinate)
    entropy = {r["entropy"] for r in seeds}
    if len(entropy) != TOTAL or [r["replicate"] for r in seeds] != list(range(1, TOTAL + 1)):
        raise ValueError("The new seed ledger must contain 199 unique indexed seeds")
    for path in [*(archive / "anchors").glob("*/seeds.tsv"), *additional_seed_paths]:
        if entropy.intersection(r["entropy"] for r in read(path)):
            raise ValueError(f"The new seed ledger overlaps {path.parent.name}")
    seed_file = anchor / "seeds.tsv"
    if seed_file.exists():
        if read(seed_file) != [dict(r, replicate=str(r["replicate"])) for r in seeds]:
            raise ValueError("The frozen new seed ledger has changed")
    else:
        write(seed_file, seeds)
    checksum = digest(seed_file)
    write(output / "new_anchor_manifest.tsv", [dict(
        anchor=anchor_name, parameter=parameter, side=bracket["side"], coordinate=coordinate,
        fixed_value=value, seeds=TOTAL, seed_sha256=checksum,
    )])
    print(f"Froze {TOTAL} unique seeds for {parameter} = {value:.17g}", flush=True)

    if not (anchor / "design.tsv").exists() and not prepare_anchor(
        model, source, anchor, parameter, value, coordinate
    ):
        valid = False
    else:
        (spec,) = read(anchor / "design.tsv")
        valid = (spec["parameter"] == parameter and float(spec["coordinate"]) == coordinate
                 and float(spec["fixed_value"]) == value and spec["seed_hash"] == checksum)
        if not valid:
            raise ValueError("The observed fit does not match the frozen anchor")
    if digest(seed_file) != checksum:
        raise ValueError("Anchor preparation changed the frozen seed ledger")
    if not valid:
        prep_hours = (process_time() - begin) / 3600
        row = dict.fromkeys(old_points[0], "")
        row.update(anchor=anchor_name, parameter=parameter, coordinate=coordinate, fixed_value=value,
                   processed=0, verified=0, unresolved=0, unrun=TOTAL, exceedances=0,
                   nflow=16, weight=1, seed_hash=checksum, p_lower=1 / (TOTAL + 1), p_upper=1,
                   mc_lower=0, mc_upper=1, decision="Observed fit unresolved", core_hours=0)
        return row, prep_hours, "Stopped before paired calibration because the observed fit was unresolved"

    prep_path = output / "anchor_preparation_cost.tsv"
    if not prep_path.exists():
        write(prep_path, [dict(core_hours=(process_time() - begin) / 3600)])
    (prep,) = read(prep_path)
    prep_hours = float(prep["core_hours"])
    overhead = prior_hours + prep_hours
    gate_path = output / "first_wave_gate.tsv"
    if not gate_path.exists():
        execute(source, [anchor], WAVE, V7_CPU_HOURS - overhead, workers=workers)
        wave_gate([anchor], gate_path, V7_CPU_HOURS - overhead)
    (gate,) = read(gate_path)
    released = gate["batch_passed"] == "True"
    write(output / "release_receipt.tsv", [dict(
        anchor=anchor_name, processed=gate["processed"], verified=gate["verified"],
        wave_core_hours=gate["core_hours"], projected_anchor_core_hours=gate["projected_core_hours"],
        preparation_and_recovery_core_hours=overhead,
        projected_primary_round_core_hours=float(gate["projected_core_hours"]) + overhead,
        projected_cost_gate_core_hours=V7_CPU_HOURS,
        quality_passed=gate["passed"], released=released,
    )])
    print(f"First wave {gate['verified']}/{gate['processed']} verified. Continue: {released}", flush=True)
    if released:
        execute(source, [anchor], TOTAL, V7_CPU_HOURS - overhead, workers=workers)
    result = summary(anchor)
    if digest(seed_file) != checksum or (not released and result["processed"] > WAVE):
        raise ValueError("Frozen seed or staged release verification failed")
    reason = "Stopped at the first-wave quality or cost gate"
    if released:
        if result["processed"] == TOTAL:
            reason = "Completed all 199 frozen replicates"
        elif result["unresolved"] >= 10:
            reason = "Stopped at the V7 unresolved-pair threshold"
        else:
            reason = "Stopped at the V7 CPU accounting threshold"
    return result, prep_hours, reason


def evidence(previous, output, before, after, points, results):
    old_sides = {side_key(r): r for r in before if r["status"] == "Unresolved"}
    new_sides = {side_key(r): r for r in after}
    rows = []
    for old in read(previous / "direction_evidence.tsv"):
        key = side_key(old)
        if key not in old_sides:
            continue
        earlier, new = old_sides[key], new_sides[key]
        name = REVIEWED_SIDES.get(key, "")
        checked = results.get(name, {})
        side_relevant = [p for p in points if p["parameter"] == key[0] and
                         (float(p["coordinate"]) - float(earlier["estimate_coordinate"]))
                         * (-1 if key[1] == "Lower" else 1) > TOL]
        row = dict(old)
        for field in SIDE_KEYS:
            label = "normalized_width" if field == "width" else field
            row[f"stage2_{label}"] = earlier[field]
            row[f"current_{label}"] = new[field]
        row.update(
            stage3_anchor=name, stage3_anchor_value=checked.get("fixed_value", ""),
            stage3_anchor_decision=checked.get("decision", ""),
            stage3_processed=checked.get("processed", ""), stage3_verified=checked.get("verified", ""),
            stage3_exceedances=checked.get("exceedances", ""), stage3_unresolved=checked.get("unresolved", ""),
            stage3_unrun=checked.get("unrun", ""),
            excluded_anchors=sum(p["decision"] == "Excluded" for p in side_relevant),
            retained_anchors=sum(p["decision"] == "Retained" for p in side_relevant),
            inconclusive_anchors=sum(p["decision"] not in {"Excluded", "Retained"} for p in side_relevant),
        )
        if checked and name == old["representative_anchor"]:
            row["representative_decision"] = checked["decision"]
        if not checked and any(earlier[k] != new[k] for k in SIDE_KEYS):
            raise ValueError("The review changed an unapproved direction")
        rows.append(row)
    if len(rows) != 19 or {side_key(r) for r in rows} != old_sides.keys():
        raise ValueError("The evidence table must cover the 19 stage-two unresolved directions")
    write(output / "direction_evidence.tsv", rows)


def run(source, archive, previous, output):
    output.mkdir(parents=True, exist_ok=True)
    with (output / ".stage3.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if (output / "run_receipt.tsv").exists():
            raise ValueError("This review already has a completion receipt")
        old_points, tested, hashes = inputs(source, archive, previous, output)
        model = open_culture(source)
        base = load_vector(model, source / "F16_w1/baseline/best.tsv")
        grid = read(source / "F16_w1/profile_summary.tsv")
        before = sides(model, base, grid, old_points)
        replay_sides(previous, before)
        write(output / "input_receipt.tsv", [dict(source=str(p.relative_to(source.parent)), sha256=h)
                                             for p, h in sorted(hashes.items())])
        anchor, pairs = process_anchor(source, archive / "anchors" / RECOVERY, output, tested[RECOVERY])
        manifest = read(output / "approved_pairs.tsv")
        starts = sum(int(r["new_starts"]) for r in pairs)
        if len(pairs) != 6 or {int(r["replicate"]) for r in pairs} != {int(r["replicate"]) for r in manifest}:
            raise ValueError("Recovery did not match the six approved pairs")
        if any(r["eligible_arms"] != "restricted" or int(r["new_starts"]) > MAX_STARTS_PER_ARM for r in pairs):
            raise ValueError("Recovery did not respect the failed-arm start limit")
        write(output / "pair_recovery.tsv", pairs)
        write(output / "recovered_anchor.tsv", [anchor])
        recovery_hours = sum(float(r["replay_cpu_seconds"]) for r in pairs) / 3600
        print(f"Completed {RECOVERY} recovery with {starts} starts. Decision: {anchor['decision']}", flush=True)

        upper = next(r for r in before if side_key(r) == (PARAMETER, "Upper"))
        alpha, prep_hours, alpha_stop = calibrate(model, source, archive, output, old_points,
                                                base, upper, recovery_hours)
        points = [anchor if p["anchor"] == RECOVERY else p for p in old_points] + [alpha]
        after = sides(model, base, grid, points)
        if any(digest(path) != checksum for path, checksum in hashes.items()):
            raise ValueError("A sealed calibration input changed during the review")
        write(output / "tested_values.tsv", points)
        write(output / "endpoint_status.tsv", after)
        evidence(previous, output, before, after, points, {RECOVERY: anchor, NEW_ANCHOR: alpha})
        write(output / "run_receipt.tsv", [dict(
            status="Complete", directions_reviewed=19,
            unresolved_directions=sum(r["status"] == "Unresolved" for r in after),
            buffer_approved_pairs=6, buffer_replayed_pairs=sum(r["outcome"] == "Replayed" for r in pairs),
            buffer_recovered_pairs=sum(r["final_status"] == "verified" for r in pairs),
            buffer_new_starts=starts, buffer_decision=anchor["decision"],
            alpha_frozen_seeds=TOTAL, alpha_processed=alpha["processed"], alpha_verified=alpha["verified"],
            alpha_decision=alpha["decision"], alpha_stop_reason=alpha_stop,
            additional_core_hours=recovery_hours + prep_hours + float(alpha["core_hours"]),
            recovery_core_hours=recovery_hours, preparation_core_hours=prep_hours,
            new_pair_core_hours=alpha["core_hours"], mu_hp_new_pairs=0, p_misseg_new_pairs=0,
        )])
        print("Sealed the primary review and all 19 evidence directions", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("source", "archive", "previous", "output"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    run(*(getattr(args, arg).resolve() for arg in ("source", "archive", "previous", "output")))

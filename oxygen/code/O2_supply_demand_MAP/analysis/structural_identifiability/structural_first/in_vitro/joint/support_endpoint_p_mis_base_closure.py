"""Confirm the final lower p_mis_base endpoint in the fixed V7 observation model."""

import argparse
import fcntl
from pathlib import Path

from records import digest, read, write
from support_alpha_recovery import verify_hashes
from support_bootstrap import exact_score, load_vector, outcomes, prepare_anchor, qualified
from support_endpoint_confirmation import write_complete
from support_endpoint_followup import audit_seeds, context, submit
from support_endpoint_four_confirmation import EXPLORATION, FOLLOWUP, FULL_RANGE, order_conflicts
from support_endpoint_two_confirmation import (
    CONFIRMATION, bracket, candidate_generators, coordinate_for, make_manifest, pair_worker,
    recoverable, recovery_worker, reduce_recovery,
)
from support_endpoints import RESOLUTION, TOL
from support_full_range import ranges_table
from support_o2_crit_array import collect_pairs
from support_p_misseg_frozen_recovery import verify_archive
from support_priority_recovery_stage2 import side_key, sides
from support_priority_recovery_stage3 import replay_sides


PREVIOUS = "20261205_v7_two_direction_confirmation_01"
FOUR = "20261204_v7_four_direction_confirmation_01"
TARGET = ("p_mis_base", "Lower")
STAGES = {
    "primary": ("p_mis_base_lower_final_primary", 0.0018608305123732482, 25599),
    "reserve": ("p_mis_base_lower_final_reserve", 0.0016402394876406385, 51199),
}
MAX_PAIRS = 76798
SEED_NAMESPACE = "20261205-v7-p-mis-base-closure-v1"
RESERVE_DECISIONS = {"Inconclusive", "Observed fit unresolved"}
DECISIVE = {"Retained", "Excluded"}


def schedule(root, output, group, stage, action, *, tasks=0, dependency=""):
    folder = output / group / stage
    folder.mkdir(parents=True, exist_ok=True)
    (output / "logs").mkdir(exist_ok=True)
    receipt = folder / f"{action}_job.tsv"
    intent = folder / f"{action}_submission_intent.tsv"
    expected = [dict(tasks=str(tasks or 1), dependency=dependency)]
    with (folder / f".{action}_submit.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if receipt.exists():
            row, = read(receipt)
            if [{k: row[k] for k in expected[0]}] != expected:
                raise ValueError("The requested array differs from its submission receipt")
            return row["job_id"]
        if intent.exists():
            raise RuntimeError(f"Submission may already exist. Reconcile Slurm before retrying {group}/{stage}/{action}")
        write(intent, expected)
        return submit(root, output, group, stage, action, tasks=tasks, dependency=dependency,
                      entrypoint=__file__, job_prefix="v7-pbase-final")


def check_seeds(output, prior):
    history = (FOUR, CONFIRMATION, EXPLORATION, FOLLOWUP, FULL_RANGE)
    audit_seeds(output, prior, older=tuple(prior.parent / run for run in history), max_pairs=MAX_PAIRS)


def closure_geometry(direction, coord):
    lo, hi = bracket(direction)
    return lo + TOL < coord < hi - TOL and max(hi - coord, coord - lo) <= RESOLUTION + TOL


def preflight(output, source, stage3, prior, model, base, grid):
    code = Path(__file__).resolve().parent
    verify_hashes(source, stage3, code / "stage3_manifest.sha256")
    verify_archive(prior, code / "pbase_prior.sha256")
    prior_receipt, = read(prior / "run_receipt.tsv")
    if prior_receipt["status"] != "Complete" or int(prior_receipt["order_conflicts"]) != 0:
        raise ValueError("The preceding campaign has not closed without ordered-evidence conflicts")
    points = read(prior / "tested_values.tsv")
    endpoints = sides(model, base, grid, points)
    replay_sides(prior, endpoints)
    direction, = (r for r in endpoints if side_key(r) == TARGET)
    if len(endpoints) != 28 or {side_key(r) for r in endpoints if r["status"] == "Unresolved"} != {TARGET}:
        raise ValueError("The sealed prior inventory differs from the approved final direction")
    if order_conflicts(direction, points):
        raise ValueError("Prior ordered calibration evidence requires review")
    if sum(row[2] for row in STAGES.values()) != MAX_PAIRS:
        raise ValueError("The registered calibration totals changed")
    for _, value, _ in STAGES.values():
        coord = coordinate_for(model, base, TARGET[0], value)
        if not closure_geometry(direction, coord) or any(p["parameter"] == TARGET[0]
                and abs(float(p["coordinate"]) - coord) <= TOL for p in points):
            raise ValueError(f"The registered unused anchor cannot close either flank: {value:.17g}")
    ref, = read(source / "F16_w1/baseline/best.tsv")
    score, error, _ = exact_score(model, base)
    _, agrees = qualified(model, read(source / "F16_w1/baseline/attempts.tsv"))
    margin = float(min(model.supply(base)[0]))
    if not agrees or margin < 0 or abs(score - float(ref["loss"])) > 1e-6:
        raise ValueError("The frozen four-readout baseline failed its independent replay")
    write(output / "baseline_replay.tsv", [dict(status="Verified", baseline=score, independent_error=error,
          minimum_supply=margin, independent_starts_agree=agrees, prior_directions=28)])


def all_points(output, prior):
    points = read(prior / "tested_values.tsv")
    for group in STAGES:
        result = output / group / "calibration/anchor_results.tsv"
        if result.exists():
            row, = read(result)
            if row["anchor"] != STAGES[group][0]:
                raise ValueError("The calibration result differs from its stage registration")
            points.append(row)
    return points


def prepare_calibration(root, output, group, info):
    source, archive, stage3, prior, model, base, grid = info
    if (output / group / "complete.tsv").exists():
        return
    if group == "primary":
        preflight(output, source, stage3, prior, model, base, grid)
    else:
        gate, = read(output / "reserve/reserve_gate.tsv")
        earlier, = read(output / "primary/calibration/anchor_results.tsv")
        replay, = read(output / "baseline_replay.tsv")
        if (gate["status"] != "Passed" or earlier["decision"] not in RESERVE_DECISIONS
                or replay["status"] != "Verified"):
            raise ValueError("The primary decision and baseline did not authorize the reserve")
    anchor, value, total = STAGES[group]
    parameter, side = TARGET
    coord = coordinate_for(model, base, parameter, value)
    place = output / group / "calibration"
    folder = place / "work" / anchor
    destination = folder / "anchors" / anchor
    receipt = place / "prepared.tsv"
    if not receipt.exists():
        points = all_points(output, prior)
        direction, = (r for r in sides(model, base, grid, points) if side_key(r) == TARGET)
        if direction["status"] != "Unresolved" or order_conflicts(direction, points) or not closure_geometry(direction, coord):
            raise ValueError("Current ordered evidence does not permit the registered anchor")
        catalog = candidate_generators(archive, prior, output)
        catalog.update({p.parent.name: p.parent for p in (prior.parent / FOUR).glob("*/*/work/*/anchors/*/generator.tsv")})
        candidates = [r for r in points if r["parameter"] == parameter and r["anchor"] in catalog and r["decision"] in DECISIVE]
        flanks = ([r for r in candidates if float(r["coordinate"]) < coord],
                  [r for r in candidates if float(r["coordinate"]) > coord])
        starts = [load_vector(model, catalog[min(flank, key=lambda r: abs(float(r["coordinate"]) - coord))["anchor"]]
                             / "generator.tsv") for flank in flanks if flank]
        recorded = folder / "preparation.tsv"
        if recorded.exists():
            row, = read(recorded)
        else:
            ready = prepare_anchor(model, source, destination, parameter, value, coord, total=total,
                                   seed_namespace=f"{SEED_NAMESPACE}-{group}-{total}", continuation_starts=starts)
            checksum = digest(destination / "seeds.tsv") if ready else ""
            row = dict(anchor=anchor, parameter=parameter, side=side, fixed_value=value, coordinate=coord,
                       denominator=total, prior_anchor="", status="Ready" if ready else "Observed fit unresolved",
                       seeds=total if ready else 0, seed_sha256=checksum)
            write(recorded, [row])
        write(receipt, [row])
    row, = read(receipt)
    if ((row["anchor"], float(row["fixed_value"]), int(row["denominator"])) != (anchor, value, total)
            or (row["parameter"], row["side"]) != TARGET
            or abs(float(row["coordinate"]) - coord) > TOL):
        raise ValueError("The observed-fit receipt differs from the approved registration")
    check_seeds(output, prior)
    dependency = ""
    if row["status"] == "Ready":
        seeds = read(destination / "seeds.tsv")
        design, = read(destination / "design.tsv")
        if (len(seeds) != total or int(row["seeds"]) != total
                or not digest(destination / "seeds.tsv") == design["seed_hash"] == row["seed_sha256"]):
            raise ValueError("The calibration denominator and seed manifest disagree")
        manifest = place / "array_task_manifest.tsv"
        registered = make_manifest([row])
        if manifest.exists():
            frozen = [(int(r["task_id"]), r["anchor"], int(r["replicate"])) for r in read(manifest)]
            if frozen != [(r["task_id"], r["anchor"], r["replicate"]) for r in registered]:
                raise ValueError("The pair-to-seed assignment changed")
        else:
            write(manifest, registered)
        job = schedule(root, output, group, "calibration", "pair", tasks=total)
        dependency = "afterany:" + job
    schedule(root, output, group, "calibration", "collect", dependency=dependency)


def collect_calibration(root, output, group, info):
    _, _, _, prior, _, _, _ = info
    place = output / group / "calibration"
    preliminary = place / "preliminary.tsv"
    manifest = output / group / "recovery/array_task_manifest.tsv"
    if not preliminary.exists():
        row, = read(place / "prepared.tsv")
        folder = place / "work" / row["anchor"]
        states = [read(p)[0] for p in sorted(folder.glob("admissions/*/state.tsv"))]
        if states:
            write(folder / "admission.tsv", states)
        result, _, _ = collect_pairs(folder, row, read(prior / "tested_values.tsv")[0])
        pending = recoverable(folder / "anchors" / row["anchor"], result) if row["status"] == "Ready" else []
        if pending:
            write(manifest, [dict(task_id=i, **pair) for i, pair in enumerate(pending, 1)])
        write(preliminary, [result])
    if manifest.exists():
        job = schedule(root, output, group, "recovery", "pair", tasks=len(read(manifest)))
        schedule(root, output, group, "recovery", "finalize", dependency="afterany:" + job)
    else:
        finalize(root, output, group, info)


def reserve_stop(result, direction, conflicts):
    if conflicts or (result["decision"] in DECISIVE and direction["status"] != "Statistical endpoint bracket"):
        return "Astra xhigh review required for disagreement with the ordered closure geometry"
    if result["decision"] in DECISIVE:
        return "The primary classification closed the endpoint bracket"
    if result["decision"] not in RESERVE_DECISIONS:
        raise ValueError("The primary outcome is not a registered reserve trigger")
    return ""


def finalize(root, output, group, info):
    _, _, _, prior, model, base, grid = info
    group_path = output / group
    place = group_path / "calibration"
    result_path = place / "anchor_results.tsv"
    if not result_path.exists():
        row, = read(place / "preliminary.tsv")
        manifest = group_path / "recovery/array_task_manifest.tsv"
        if manifest.exists():
            folder = place / "work" / row["anchor"] / "anchors" / row["anchor"]
            entries = read(manifest)
            row, audit = reduce_recovery(outcomes(folder), row, group_path, entries)
            write(group_path / "recovery/recovery_outcomes.tsv", audit)
            write(folder / "calibration.tsv", [row])
        write(result_path, [row])
    row, = read(result_path)
    points = all_points(output, prior)
    direction, = (r for r in sides(model, base, grid, points) if side_key(r) == TARGET)
    conflicts = order_conflicts(direction, points)
    if conflicts:
        write(group_path / "adjudication_required.tsv", conflicts)
    if row["decision"] in DECISIVE and direction["status"] != "Statistical endpoint bracket":
        write(group_path / "geometry_adjudication_required.tsv",
              [dict(anchor=row["anchor"], decision=row["decision"], width=direction["width"],
                    requested_model="Astra", requested_reasoning="xhigh")])
    if group == "primary":
        reason = reserve_stop(row, direction, conflicts)
        if reason:
            write_complete(output, "reserve", reason)
        elif not (output / "reserve/complete.tsv").exists():
            write(output / "reserve/reserve_gate.tsv", [dict(status="Passed", primary_decision=row["decision"],
                  fixed_value=STAGES["reserve"][1], denominator=STAGES["reserve"][2])])
            schedule(root, output, "reserve", "calibration", "prepare")
    write_complete(output, group, "Registered calibration and available frozen recovery collected")
    publish(output, prior, model, base, grid)


def publish(output, prior, model, base, grid):
    with (output / ".publish.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (output / "run_receipt.tsv").exists() or not all((output / g / "complete.tsv").exists() for g in STAGES):
            return
        check_seeds(output, prior)
        points = all_points(output, prior)
        endpoints = sides(model, base, grid, points)
        previous = read(prior / "direction_evidence.tsv")
        index = {side_key(r): r for r in endpoints}
        direction = index[TARGET]
        results = [read(p)[0] for group in STAGES if (p := output / group / "calibration/anchor_results.tsv").exists()]
        conflicts = order_conflicts(direction, points)
        anomaly = bool(conflicts) or any((output / group / "geometry_adjudication_required.tsv").exists() for group in STAGES)
        if anomaly:
            direction = dict(direction, status="Unresolved", reason="Astra xhigh review required")
        evidence = []
        for old in previous:
            if side_key(old) != TARGET:
                evidence.append(old)
                continue
            reasons = "; ".join(f'{row["fixed_value"]}: {row["decision"]}' for row in results)
            stop, = read(output / "reserve/complete.tsv")
            evidence.append(dict(direction, previous_status=old["status"], previous_retained=old["retained"],
                                 previous_excluded=old["excluded"], previous_width=old["width"],
                                 followup_anchors=" ".join(r["anchor"] for r in results),
                                 range_disposition=direction["status"],
                                 range_stop_reason=f"{direction['reason']}. {reasons}. {stop['reason']}"))
        if len(evidence) != 28 or len(index) != 28:
            raise ValueError("The final tables must contain 28 endpoint directions")
        scheduled = sum(int(read(p)[0]["tasks"]) for p in output.glob("*/calibration/pair_job.tsv"))
        admitted = sum(int(row["denominator"]) for p in output.glob("*/calibration/prepared.tsv")
                       for row in read(p) if row["status"] == "Ready")
        if scheduled != admitted or scheduled > MAX_PAIRS:
            raise ValueError("Observed submissions differ from the approved calibration budget")
        if conflicts:
            write(output / "adjudication_required.tsv", conflicts)
        write(output / "anchor_results.tsv", results)
        write(output / "tested_values.tsv", points)
        write(output / "endpoint_status.tsv", endpoints)
        write(output / "direction_evidence.tsv", evidence)
        ranges_table(output, evidence)
        recovery = sum(int(read(p)[0]["tasks"]) for p in output.glob("*/recovery/pair_job.tsv"))
        write(output / "run_receipt.tsv", [dict(status="Complete", directions=28, parameters=14,
              unresolved_directions=sum(r["status"] == "Unresolved" for r in evidence),
              order_conflicts=len(conflicts), adjudication_required=anomaly,
              scheduled_pairs=scheduled, processed_pairs=sum(int(r["processed"]) for r in results),
              verified_pairs=sum(int(r["verified"]) for r in results), same_draw_recovery_tasks=recovery,
              pair_and_recovery_core_hours=sum(float(r["core_hours"]) for r in results),
              condition="V7 four readouts, 16 fixed flow samples, and strict donor inheritance")])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("group", choices=STAGES)
    parser.add_argument("stage", choices=("calibration", "recovery"))
    parser.add_argument("action", choices=("prepare", "pair", "collect", "finalize"))
    args = parser.parse_args()
    root, output, group, stage, action = args.root, args.output, args.group, args.stage, args.action
    if action == "pair":
        (pair_worker if stage == "calibration" else recovery_worker)(root, output, group)
        return
    actions = {("calibration", "prepare"): prepare_calibration, ("calibration", "collect"): collect_calibration,
               ("recovery", "finalize"): finalize}
    if (stage, action) not in actions:
        parser.error("The action does not match its stage")
    (output / group).mkdir(parents=True, exist_ok=True)
    (output / "logs").mkdir(exist_ok=True)
    with (output / group / ".controller.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        actions[(stage, action)](root, output, group, context(root, PREVIOUS))


if __name__ == "__main__":
    main()

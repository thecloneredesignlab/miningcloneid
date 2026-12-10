"""Review the frozen O2_crit anchor and release one conditional new anchor."""

import argparse
import fcntl
import os
from pathlib import Path

from records import digest, read, write
from support_alpha_recovery import verify_hashes
from support_bootstrap import TOTAL, load_vector, open_culture
from support_endpoints import native
from support_p_misseg_frozen_recovery import approved_pairs, verify_archive
from support_p_misseg_independent import update_evidence
from support_priority_recovery import MAX_STARTS_PER_ARM, process_anchor
from support_priority_recovery_stage2 import side_key, sides
from support_priority_recovery_stage3 import calibrate, replay_sides


TARGET = ("O2_crit", "Lower")
OLD_ANCHOR = "b025_1_O2_crit"
NEW_ANCHOR = "o2_crit_lower_gap_anchor"
APPROVED = dict.fromkeys((72, 93, 118, 131, 144, 165, 196), "restricted")
BRANCH = {
    "Excluded": (0.9826388888888618, 2.0969442460803798),
    "Inconclusive": (0.9791666666666379, 2.024492902223892),
}
HANDOFF_FILES = ("run_receipt.tsv", "calibration.tsv", "tested_values.tsv", "endpoint_status.tsv", "direction_evidence.tsv")


def recover(source, archive, previous, output, model, base, grid):
    points = read(previous / "tested_values.tsv")
    before = sides(model, base, grid, points)
    replay_sides(previous, before)
    old, = (p for p in points if p["anchor"] == OLD_ANCHOR)
    if (old["processed"], old["unresolved"], old["exceedances"], old["decision"]) != ("199", "7", "3", "Inconclusive"):
        raise ValueError("The frozen 1.88701 anchor does not match the approved ledger")
    anchor = archive / "anchors" / OLD_ANCHOR
    eligible = approved_pairs(anchor, approved=APPROVED, total=TOTAL)
    order = [p["replicate"] for p in eligible]
    write(output / "approved_pairs.tsv", eligible)
    protected = {path: digest(path) for path in (*anchor.glob("*.tsv"), *anchor.glob("draws/*/pair.tsv"))}
    for rep in order:
        for name in ("observations.tsv", "restricted.tsv", "unrestricted.tsv"):
            path = anchor / "draws" / f"{rep:03d}" / name
            protected[path] = digest(path)
    result, pairs = process_anchor(source, anchor, output, old, total=TOTAL, recovery_order=order)
    starts = list((output / "anchors").glob("*/*/*_admitted.tsv"))
    if ([int(row["replicate"]) for row in pairs] != order or result["decision"] not in BRANCH
            or any(row["eligible_arms"] != "restricted" or int(row["new_starts"]) > MAX_STARTS_PER_ARM for row in pairs)
            or len(starts) != sum(int(row["new_starts"]) for row in pairs) or len(starts) > 14
            or any(not path.name.startswith("restricted_") for path in starts)):
        raise ValueError("The archived recovery exceeded the seven failed constrained arms")
    if any(digest(path) != checksum for path, checksum in protected.items()):
        raise ValueError("A frozen recovery input changed")
    recovered = [row for row in pairs if row["final_status"] == "verified"]
    non_exceedances = sum(float(row["statistic"]) < float(old["observed_rise"]) for row in recovered)
    if (result["decision"] == "Excluded") != (non_exceedances == len(eligible)):
        raise ValueError("Exclusion requires seven verified non-exceedances")
    updated = [result if p["anchor"] == OLD_ANCHOR else p for p in points]
    after = sides(model, base, grid, updated)
    write(output / "before_recovery_summary.tsv", [old])
    write(output / "pair_recovery.tsv", pairs)
    write(output / "calibration.tsv", [result])
    write(output / "tested_values.tsv", updated)
    write(output / "endpoint_status.tsv", after)
    update_evidence(previous, output, before, after, updated, result, phase="o2_crit_188701_recovery",
                    target=TARGET, tracked_directions=16)
    coordinate, value = BRANCH[result["decision"]]
    write(output / "run_receipt.tsv", [dict(
        status="Complete", attempted_pairs=sum(row["outcome"] == "Replayed" for row in pairs),
        recovered_pairs=len(recovered), recovered_non_exceedances=non_exceedances, starts=len(starts),
        decision=result["decision"], next_coordinate=coordinate, next_fixed_value=value,
        recovery_cpu_seconds=sum(float(row["replay_cpu_seconds"]) for row in pairs),
        new_bootstrap_datasets=0,
    )])
    write(output / "handoff_checksums.tsv", [dict(file=name, sha256=digest(output / name)) for name in HANDOFF_FILES])
    print(f"Frozen O2_crit recovery: {result['decision']}. Selected new anchor: {value:.17g}.", flush=True)


def verify_handoff(recovery):
    rows = read(recovery / "handoff_checksums.tsv")
    if tuple(row["file"] for row in rows) != HANDOFF_FILES:
        raise ValueError("The frozen recovery handoff is incomplete")
    if any(digest(recovery / row["file"]) != row["sha256"] for row in rows):
        raise ValueError("The frozen recovery handoff changed")


def run_new(source, archive, stage3, previous, output, model, base, grid):
    recovery = output / "recovery"
    verify_handoff(recovery)
    receipt, = read(recovery / "run_receipt.tsv")
    decision, = (r["decision"] for r in read(recovery / "calibration.tsv"))
    coordinate, value = BRANCH[decision]
    if (receipt["status"] != "Complete" or receipt["decision"] != decision
            or float(receipt["next_coordinate"]) != coordinate or float(receipt["next_fixed_value"]) != value
            or abs(native(model, base, TARGET[0], coordinate) - value) > 1e-12):
        raise ValueError("The new anchor does not match the approved recovery branch")
    points = read(recovery / "tested_values.tsv")
    before = sides(model, base, grid, points)
    replay_sides(recovery, before)
    bracket = next(row for row in before if side_key(row) == TARGET)
    protected_seeds = [
        *stage3.glob("anchors/*/seeds.tsv"),
        *previous.parent.glob("20261202_v7_buffer_beta_upper_midpoints_01/midpoint_*/anchors/*/seeds.tsv"),
        *previous.parent.glob("20261203_v7_p_misseg_lower_independent399_01/anchors/*/seeds.tsv"),
        *previous.parent.glob("20261203_v7_o2_crit_lower_single_anchor_01/anchors/*/seeds.tsv"),
    ]
    prior_hours = float(receipt["recovery_cpu_seconds"]) / 3600
    result, preparation_hours, stop = calibrate(
        model, source, archive, output, points, base, bracket, prior_hours,
        anchor_name=NEW_ANCHOR, parameter=TARGET[0], coordinate=coordinate,
        additional_seed_paths=protected_seeds, workers=int(os.environ.get("SLURM_CPUS_PER_TASK", "4")),
    )
    if result["processed"] + result["unrun"] != TOTAL:
        raise ValueError("The new anchor did not use the registered 199-pair denominator")
    verify_handoff(recovery)
    updated = [*points, result]
    after = sides(model, base, grid, updated)
    write(output / "anchor_results.tsv", [result])
    write(output / "tested_values.tsv", updated)
    write(output / "endpoint_status.tsv", after)
    update_evidence(recovery, output, before, after, updated, result, phase="o2_crit_gap_review",
                    target=TARGET, tracked_directions=16)
    write(output / "run_receipt.tsv", [dict(
        status="Complete", recovery_decision=decision, new_anchor=NEW_ANCHOR, fixed_value=value,
        planned_pairs=TOTAL, processed_pairs=result["processed"], verified_pairs=result["verified"],
        unresolved_pairs=result["unresolved"], unrun_pairs=result["unrun"], exceedances=result["exceedances"],
        decision=result["decision"], stop_reason=stop, core_hours=prior_hours + preparation_hours + float(result["core_hours"]),
        directions_reviewed=16, unresolved_directions=sum(row["status"] == "Unresolved" for row in after),
        buffer_beta_new_pairs=0, mu_hp_new_pairs=0, o2_crit_217199_new_starts=0,
    )])
    print(f"Conditional O2_crit anchor complete. Decision: {result['decision']}. {stop}.", flush=True)


def run(phase, source, archive, stage3, previous, stage3_manifest, previous_manifest, output):
    output.mkdir(parents=True, exist_ok=True)
    with (output / ".o2-crit-gap.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        destination = output / "recovery" if phase == "recover" else output
        if (destination / "run_receipt.tsv").exists():
            raise ValueError("The approved phase already completed")
        verify_hashes(source, stage3, stage3_manifest)
        verify_archive(previous, previous_manifest)
        previous_receipt, = read(previous / "run_receipt.tsv")
        if (previous_receipt["status"], previous_receipt["decision"], previous_receipt["unresolved_directions"]) != (
            "Complete", "Excluded", "16"
        ):
            raise ValueError("The completed 1.63943 O2_crit recovery is required")
        model = open_culture(source)
        base = load_vector(model, source / "F16_w1/baseline/best.tsv")
        grid = read(source / "F16_w1/profile_summary.tsv")
        if phase == "recover":
            recover(source, archive, previous, destination, model, base, grid)
        else:
            run_new(source, archive, stage3, previous, output, model, base, grid)
        verify_hashes(source, stage3, stage3_manifest)
        verify_archive(previous, previous_manifest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("recover", "calibrate"))
    fields = ("source", "archive", "stage3", "previous", "stage3_manifest", "previous_manifest", "output")
    for field in fields:
        parser.add_argument(field, type=Path)
    args = parser.parse_args()
    run(args.phase, *(getattr(args, field).resolve() for field in fields))

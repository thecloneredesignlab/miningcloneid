"""Recover the six frozen V7 alpha_o2 restricted fits and publish an evidence overlay."""

import argparse
import fcntl
from pathlib import Path

from records import digest, read, write
from support_bootstrap import TOTAL, load_vector, open_culture, outcomes
from support_endpoints import TOL
from support_priority_recovery import MAX_STARTS_PER_ARM, failed_arms, process_anchor
from support_priority_recovery_stage2 import SIDE_KEYS, side_key, sides
from support_priority_recovery_stage3 import COORDINATE, NEW_ANCHOR, replay_sides


TARGET = ("alpha_o2", "Upper")
APPROVED = (80, 103, 123, 127, 157, 173)


def verify_hashes(source, previous, manifest):
    for line in manifest.read_text().splitlines():
        checksum, relative = line.split("  ", 1)
        if digest(previous / relative) != checksum:
            raise ValueError(f"Stage-three archive changed: {relative}")
    for row in read(previous / "input_receipt.tsv"):
        if digest(source.parent / row["source"]) != row["sha256"]:
            raise ValueError(f"Stage-three source changed: {row['source']}")


def approved_pairs(anchor):
    design, = read(anchor / "design.tsv")
    if (design["parameter"] != TARGET[0] or float(design["coordinate"]) != COORDINATE
            or abs(float(design["fixed_value"]) - 0.5109485743270583) > TOL):
        raise ValueError("The design does not match the approved alpha_o2 anchor")
    if len(read(anchor / "seeds.tsv")) != TOTAL:
        raise ValueError("The original 199-seed ledger is required")
    draws = outcomes(anchor)
    eligible = [r for r in draws if r["status"] == "unresolved"]
    if len(draws) != TOTAL or tuple(int(r["replicate"]) for r in eligible) != APPROVED:
        raise ValueError("The frozen failed pairs do not match the six approved indices")
    for row in eligible:
        folder = anchor / "draws" / f"{int(row['replicate']):03d}"
        if (failed_arms(row) != ["restricted"] or row["nested"] != "True"
                or digest(folder / "observations.tsv") != row["dataset_hash"]):
            raise ValueError(f"Archived arm or dataset verification failed: {folder.name}")
    return eligible


def update_evidence(previous, output, before, after, points, result):
    old_sides = {side_key(r): r for r in before}
    new_sides = {side_key(r): r for r in after}
    if any(new_sides[k] != old_sides[k] for k in old_sides.keys() - {TARGET}):
        raise ValueError("An unapproved direction changed")
    old, new = old_sides[TARGET], new_sides[TARGET]
    relevant = [p for p in points if p["parameter"] == TARGET[0]
                and float(p["coordinate"]) - float(new["estimate_coordinate"]) > TOL]
    rows = []
    for previous_row in read(previous / "direction_evidence.tsv"):
        row = dict(previous_row)
        reviewed = side_key(row) == TARGET
        for field in SIDE_KEYS:
            label = "normalized_width" if field == "width" else field
            row[f"before_alpha_recovery_{label}"] = old[field] if reviewed else ""
            if reviewed:
                row[f"current_{label}"] = new[field]
        for field in ("anchor", "decision", "verified", "unresolved", "exceedances"):
            row[f"alpha_recovery_{field}"] = result[field] if reviewed else ""
        if reviewed:
            row["excluded_anchors"] = sum(p["decision"] == "Excluded" for p in relevant)
            row["retained_anchors"] = sum(p["decision"] == "Retained" for p in relevant)
            row["inconclusive_anchors"] = sum(p["decision"] not in {"Excluded", "Retained"} for p in relevant)
            if row["representative_anchor"] == NEW_ANCHOR:
                row["representative_decision"] = result["decision"]
        rows.append(row)
    keys = {side_key(r) for r in rows}
    if len(rows) != 19 or len(keys) != 19 or TARGET not in keys:
        raise ValueError("The update must preserve the 19 tracked directions")
    write(output / "direction_evidence.tsv", rows)


def run(source, previous, manifest, output):
    output.mkdir(parents=True, exist_ok=True)
    with (output / ".alpha-recovery.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if (output / "run_receipt.tsv").exists():
            raise ValueError("This alpha_o2 review already completed")
        verify_hashes(source, previous, manifest)
        stage3, = read(previous / "run_receipt.tsv")
        if stage3["status"] != "Complete" or stage3["alpha_decision"] != "Inconclusive":
            raise ValueError("The archived alpha_o2 decision is not eligible for recovery")
        anchor = previous / "anchors" / NEW_ANCHOR
        eligible = approved_pairs(anchor)
        write(output / "approved_pairs.tsv", [dict(
            replicate=r["replicate"], arm="restricted", dataset_sha256=r["dataset_hash"],
            max_additional_starts=MAX_STARTS_PER_ARM,
        ) for r in eligible])
        checksum = digest(manifest)
        points = read(previous / "tested_values.tsv")
        old, = (p for p in points if p["anchor"] == NEW_ANCHOR)
        model = open_culture(source)
        base = load_vector(model, source / "F16_w1/baseline/best.tsv")
        grid = read(source / "F16_w1/profile_summary.tsv")
        before = sides(model, base, grid, points)
        replay_sides(previous, before)
        result, pairs = process_anchor(source, anchor, output, old)
        starts = list((output / "anchors").glob("*/*/*_admitted.tsv"))
        if (tuple(int(r["replicate"]) for r in pairs) != APPROVED
                or result["processed"] != TOTAL or result["decision"] not in {"Inconclusive", "Excluded"}
                or len(starts) != sum(int(r["new_starts"]) for r in pairs) or len(starts) > 12
                or any(r["eligible_arms"] != "restricted" or int(r["new_starts"]) > MAX_STARTS_PER_ARM
                       for r in pairs) or any(not p.name.startswith("restricted_") for p in starts)):
            raise ValueError("The recovery exceeded its frozen allocation")
        if digest(manifest) != checksum:
            raise ValueError("The transfer manifest changed during recovery")
        verify_hashes(source, previous, manifest)
        updated = [result if p["anchor"] == NEW_ANCHOR else p for p in points]
        after = sides(model, base, grid, updated)
        write(output / "pair_recovery.tsv", pairs)
        write(output / "calibration.tsv", [result])
        write(output / "tested_values.tsv", updated)
        write(output / "endpoint_status.tsv", after)
        update_evidence(previous, output, before, after, updated, result)
        write(output / "run_receipt.tsv", [dict(
            status="Complete", original_manifest_sha256=checksum, reviewed_directions=19,
            unresolved_directions=sum(r["status"] == "Unresolved" for r in after),
            approved_pairs=len(eligible), attempted_pairs=sum(r["outcome"] == "Replayed" for r in pairs),
            recovered_pairs=result["verified"] - int(old["verified"]),
            recovered_non_exceedances=result["verified"] - int(old["verified"]) -
            (result["exceedances"] - int(old["exceedances"])),
            starts=len(starts), decision=result["decision"],
            stop_reason=("Exclusion established" if result["decision"] == "Excluded" else
                         "Remaining recovery could not establish exclusion"),
            recovery_cpu_seconds=sum(float(r["replay_cpu_seconds"]) for r in pairs),
            new_bootstrap_datasets=0, mu_hp_new_pairs=0, p_misseg_new_pairs=0,
        )])
        print(f"Alpha recovery complete after {len(starts)} starts. Decision: {result['decision']}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("source", "previous", "manifest", "output"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    run(*(getattr(args, arg).resolve() for arg in ("source", "previous", "manifest", "output")))

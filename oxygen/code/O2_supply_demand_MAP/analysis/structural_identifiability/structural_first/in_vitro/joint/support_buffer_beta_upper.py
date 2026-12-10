"""Calibrate up to two upper buffer_beta midpoints on frozen V7 inputs."""

import argparse
import fcntl
from pathlib import Path

from records import digest, read, write
from support_alpha_recovery import verify_hashes
from support_bootstrap import TOTAL, load_vector, open_culture
from support_endpoints import RESOLUTION, TOL, native
from support_priority_recovery_stage2 import SIDE_KEYS, side_key, sides
from support_priority_recovery_stage3 import V7_CPU_HOURS, calibrate, replay_sides


PARAMETER = "buffer_beta"
TARGET = (PARAMETER, "Upper")
FIRST_COORDINATE = 0.7146009666154199
DECISIVE = {"Excluded", "Retained"}


def verify_inputs(source, stage3, previous, stage3_manifest, previous_manifest):
    verify_hashes(source, stage3, stage3_manifest)
    for line in previous_manifest.read_text().splitlines():
        checksum, relative = line.split("  ", 1)
        if digest(previous / relative) != checksum:
            raise ValueError(f"The alpha recovery archive changed: {relative}")
    receipt, = read(previous / "run_receipt.tsv")
    if (receipt["status"] != "Complete" or receipt["unresolved_directions"] != "17"
            or receipt["original_manifest_sha256"] != digest(stage3_manifest)):
        raise ValueError("The sealed alpha recovery is required")


def midpoint(upper):
    return (float(upper["retained_coordinate"]) + float(upper["excluded_coordinate"])) / 2


def update_evidence(previous, output, before, after, points, results):
    old = {side_key(r): r for r in before}
    new = {side_key(r): r for r in after}
    if any(old[k] != new[k] for k in old.keys() - {TARGET}):
        raise ValueError("An unapproved direction changed")
    reviewed = {k for k, row in old.items() if row["status"] == "Unresolved"}
    rows = []
    relevant = [p for p in points if p["parameter"] == PARAMETER
                and float(p["coordinate"]) > float(old[TARGET]["estimate_coordinate"]) + TOL]
    for record in read(previous / "direction_evidence.tsv"):
        key = side_key(record)
        if key not in reviewed:
            continue
        row = dict(record)
        for field in SIDE_KEYS:
            label = "normalized_width" if field == "width" else field
            row[f"before_midpoints_{label}"] = old[key][field]
            row[f"current_{label}"] = new[key][field]
        for i in (1, 2):
            anchor = results[i - 1] if key == TARGET and len(results) >= i else {}
            for field in ("anchor", "fixed_value", "decision", "processed", "verified", "unresolved"):
                row[f"midpoint_{i}_{field}"] = anchor.get(field, "")
        if key == TARGET:
            row["excluded_anchors"] = sum(p["decision"] == "Excluded" for p in relevant)
            row["retained_anchors"] = sum(p["decision"] == "Retained" for p in relevant)
            row["inconclusive_anchors"] = sum(p["decision"] not in DECISIVE for p in relevant)
        rows.append(row)
    if len(rows) != 17 or {side_key(r) for r in rows} != reviewed:
        raise ValueError("The evidence update must cover all 17 previously unresolved directions")
    write(output / "direction_evidence.tsv", rows)


def run(source, archive, stage3, previous, stage3_manifest, previous_manifest, output):
    output.mkdir(parents=True, exist_ok=True)
    with (output / ".midpoint.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if (output / "run_receipt.tsv").exists():
            raise ValueError("The midpoint review already completed")
        verify_inputs(source, stage3, previous, stage3_manifest, previous_manifest)
        hashes = {p: digest(p) for p in (stage3_manifest, previous_manifest)}
        model = open_culture(source)
        base = load_vector(model, source / "F16_w1/baseline/best.tsv")
        grid = read(source / "F16_w1/profile_summary.tsv")
        points = read(previous / "tested_values.tsv")
        before = sides(model, base, grid, points)
        replay_sides(previous, before)
        upper = next(r for r in before if side_key(r) == TARGET)
        if upper["status"] != "Unresolved" or abs(midpoint(upper) - FIRST_COORDINATE) > 1e-12:
            raise ValueError("The sealed bracket does not match the authorized first midpoint")
        protected = list((stage3 / "anchors").glob("*/seeds.tsv"))
        results, accounting = [], []
        spent = 0.0
        after = before
        stop = "Both authorized midpoints were reviewed"
        for i in (1, 2):
            coordinate = midpoint(upper)
            name = f"buffer_beta_upper_midpoint_{i}"
            folder = output / f"midpoint_{i}"
            value = native(model, base, PARAMETER, coordinate)
            print(f"Reviewing midpoint {i} at buffer_beta = {value:.17g}", flush=True)
            result, prep, reason = calibrate(model, source, archive, folder, points, base, upper, spent,
                                             anchor_name=name, parameter=PARAMETER, coordinate=coordinate,
                                             additional_seed_paths=protected)
            protected.append(folder / "anchors" / name / "seeds.tsv")
            results.append(result)
            points.append(result)
            spent += prep + float(result["core_hours"])
            after = sides(model, base, grid, points)
            upper = next(r for r in after if side_key(r) == TARGET)
            accounting.append(dict(
                midpoint=i, anchor=name, fixed_value=value, coordinate=coordinate, design_seeds=TOTAL,
                processed=result["processed"], verified=result["verified"], decision=result["decision"],
                stop_reason=reason, preparation_core_hours=prep, pair_core_hours=result["core_hours"],
                cumulative_core_hours=spent, retained=upper["retained"], excluded=upper["excluded"],
                normalized_width=upper["width"], direction_status=upper["status"],
            ))
            write(output / "midpoint_results.tsv", accounting)
            print(f"Midpoint {i}: {result['decision']}. Bracket width {upper['width']}", flush=True)
            if result["decision"] not in DECISIVE:
                stop = f"Midpoint {i} did not yield a decision"
                break
            if upper["width"] <= RESOLUTION + TOL:
                stop = "The upper bracket reached the registered resolution"
                break
            if spent >= V7_CPU_HOURS - 0.12:
                stop = "The V7 CPU allocation is exhausted"
                break
        if any(digest(path) != checksum for path, checksum in hashes.items()):
            raise ValueError("A frozen manifest changed during the midpoint review")
        verify_inputs(source, stage3, previous, stage3_manifest, previous_manifest)
        pairs = sum(int(r["processed"]) for r in results)
        if pairs > 2 * TOTAL or (len(results) == 2 and results[0]["decision"] not in DECISIVE):
            raise ValueError("The midpoint run exceeded its authorization")
        write(output / "anchor_results.tsv", results)
        write(output / "tested_values.tsv", points)
        write(output / "endpoint_status.tsv", after)
        update_evidence(previous, output, before, after, points, results)
        write(output / "run_receipt.tsv", [dict(
            status="Complete", anchors_reviewed=len(results), anchors_decided=sum(r["decision"] in DECISIVE for r in results),
            pairs_processed=pairs, pairs_verified=sum(int(r["verified"]) for r in results), core_hours=spent,
            directions_reviewed=17, unresolved_directions=sum(r["status"] == "Unresolved" for r in after),
            stop_reason=stop, p_misseg_new_pairs=0, O2_crit_new_pairs=0, mu_hp_new_pairs=0,
            alpha_recovery_manifest_sha256=hashes[previous_manifest], stage3_manifest_sha256=hashes[stage3_manifest],
        )])
        print("Sealed the upper buffer_beta review and all 17 evidence directions", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    fields = ("source", "archive", "stage3", "previous", "stage3_manifest", "previous_manifest", "output")
    for arg in fields:
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    run(*(getattr(args, arg).resolve() for arg in fields))

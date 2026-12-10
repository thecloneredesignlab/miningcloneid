"""Recover archived V7 pairs and calibrate the four tightest eligible brackets."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import os
from time import process_time

from records import digest, read, write
from support_alpha_recovery import verify_hashes
from support_bootstrap import TOTAL, load_vector, open_culture, outcomes, prepare_anchor
from support_endpoints import TOL, native
from support_o2_crit_array import collect_pairs, run_pair
from support_p_misseg_frozen_recovery import verify_archive
from support_priority_recovery import MAX_STARTS_PER_ARM, failed_arms, process_anchor
from support_priority_recovery_stage2 import SIDE_KEYS, side_key, sides
from support_priority_recovery_stage3 import replay_sides


RECOVERY_GROUPS = (
    ("b014_3_buffer_n_exp",), ("b007_3_buffer_smax",), ("b007_1_p_misseg",),
    ("b024_1_n_O",), ("b003_1_buffer_smax", "b013_1_buffer_smax"),
    ("b006_1_gamma_growth",), ("b013_2_k_o_mis",),
)
ELIGIBLE = {
    ("buffer_n_exp", "Lower"), ("buffer_smax", "Lower"), ("buffer_smax", "Upper"),
    ("p_misseg", "Upper"), ("n_O", "Upper"), ("n_O", "Lower"),
    ("gamma_growth", "Upper"), ("k_o_mis", "Upper"),
}
DECISIVE = {"Excluded", "Retained"}


def load_context(source, stage3, previous, stage3_manifest, previous_manifest):
    verify_hashes(source, stage3, stage3_manifest)
    verify_archive(previous, previous_manifest)
    receipt, = read(previous / "run_receipt.tsv")
    if (receipt["status"], receipt["decision"], receipt["unresolved_directions"]) != ("Complete", "Retained", "15"):
        raise ValueError("The sealed O2_crit array with 15 unresolved directions is required")
    model = open_culture(source)
    base = load_vector(model, source / "F16_w1/baseline/best.tsv")
    grid = read(source / "F16_w1/profile_summary.tsv")
    points = read(previous / "tested_values.tsv")
    before = sides(model, base, grid, points)
    replay_sides(previous, before)
    return model, base, grid, points, before


def recovery_group(source, archive, output, tested, names):
    reports = []
    for name in names:
        original = archive / "anchors" / name
        old = tested[name]
        rows = outcomes(original)
        failed = [r for r in rows if r["status"] == "unresolved"]
        if len(rows) != TOTAL or len(failed) != int(old["unresolved"]) or old["decision"] != "Inconclusive":
            raise ValueError(f"The archived pair ledger changed: {name}")
        approved = {}
        for row in failed:
            i = int(row["replicate"])
            folder = original / "draws" / f"{i:03d}"
            arms = failed_arms(row)
            if not arms or row["nested"] != "True" or digest(folder / "observations.tsv") != row["dataset_hash"]:
                raise ValueError(f"The archived failed arm binding changed: {name}/{i}")
            approved[i] = (arms, max(float(fit["cpu"]) for arm in arms for fit in read(folder / f"{arm}.tsv")))
        order = sorted(approved, key=lambda i: (approved[i][1], i))
        destination = output / "recovery" / name
        result, pairs = process_anchor(source, original, destination, old, recovery_order=order)
        for row in pairs:
            arms = approved[int(row["replicate"])][0]
            if row["eligible_arms"] != ",".join(arms) or int(row["new_starts"]) > MAX_STARTS_PER_ARM * len(arms):
                raise ValueError(f"Recovery exceeded its archived failed-arm allocation: {name}")
        write(destination / "pair_recovery.tsv", pairs)
        write(destination / "calibration.tsv", [result])
        reports.append(dict(
            anchor=name, parameter=result["parameter"], fixed_value=result["fixed_value"],
            old_decision=old["decision"], decision=result["decision"], approved_pairs=len(failed),
            attempted_pairs=sum(row["outcome"] == "Replayed" for row in pairs),
            recovered_pairs=sum(row["final_status"] == "verified" for row in pairs),
            starts=sum(int(row["new_starts"]) for row in pairs),
            cpu_seconds=sum(float(row["replay_cpu_seconds"]) for row in pairs),
        ))
        if result["decision"] in DECISIVE:
            break
    return reports


def select_anchors(model, base, after, points):
    candidates = [row for row in after if side_key(row) in ELIGIBLE and row["status"] == "Unresolved"
                  and row["width"] and row["candidate"] != ""]
    entries = []
    for row in sorted(candidates, key=lambda r: (float(r["width"]), side_key(r)))[:4]:
        name, side = side_key(row)
        coordinate = float(row["candidate"])
        retained, excluded = (float(row[f"{k}_coordinate"]) for k in ("retained", "excluded"))
        if (not min(retained, excluded) < coordinate < max(retained, excluded)
                or any(p["parameter"] == name and abs(float(p["coordinate"]) - coordinate) <= TOL for p in points)):
            raise ValueError(f"The registered candidate lies outside its new bracket: {name} {side}")
        entries.append(dict(anchor=f"{name}_{side.lower()}_parallel_anchor", parameter=name, side=side,
                            coordinate=coordinate, fixed_value=native(model, base, name, coordinate),
                            width_before=float(row["width"])))
    return entries


def prepare(source, archive, stage3, previous, stage3_manifest, previous_manifest, output):
    if (output / "preparation_receipt.tsv").exists():
        raise ValueError("The parallel round preparation already completed")
    model, base, grid, points, before = load_context(source, stage3, previous, stage3_manifest, previous_manifest)
    tested = {p["anchor"]: p for p in points}
    with ProcessPoolExecutor(max_workers=len(RECOVERY_GROUPS)) as pool:
        jobs = [pool.submit(recovery_group, source, archive, output, tested, group) for group in RECOVERY_GROUPS]
        reports = [row for future in jobs for row in future.result()]
    write(output / "recovery_results.tsv", reports)
    replacements = {r["anchor"]: read(output / "recovery" / r["anchor"] / "calibration.tsv")[0] for r in reports}
    recovered = [replacements.get(p["anchor"], p) for p in points]
    after = sides(model, base, grid, recovered)
    write(output / "after_recovery_tested_values.tsv", recovered)
    write(output / "after_recovery_endpoint_status.tsv", after)
    entries = select_anchors(model, base, after, recovered)

    old_manifests = [*archive.glob("anchors/*/seeds.tsv"), *stage3.glob("anchors/*/seeds.tsv"),
                     *previous.glob("anchors/*/seeds.tsv"),
                     *previous.parent.glob("20261202_v7_buffer_beta_upper_midpoints_01/midpoint_*/anchors/*/seeds.tsv"),
                     *previous.parent.glob("20261203_v7_p_misseg_lower_independent399_01/anchors/*/seeds.tsv"),
                     *previous.parent.glob("20261203_v7_o2_crit_lower_single_anchor_01/anchors/*/seeds.tsv"),
                     *previous.parent.glob("20261203_v7_o2_crit_lower_gap_01/anchors/*/seeds.tsv")]
    entropy = {row["entropy"] for path in old_manifests for row in read(path)}
    tasks = []
    for entry in entries:
        name = entry["anchor"]
        folder = output / "new" / name
        anchor = folder / "anchors" / name
        started = process_time()
        ready = prepare_anchor(model, source, anchor, entry["parameter"], entry["fixed_value"], entry["coordinate"])
        checksum = ""
        if ready:
            seeds = read(anchor / "seeds.tsv")
            draw_entropy = {r["entropy"] for r in seeds}
            if ([int(r["replicate"]) for r in seeds] != list(range(1, TOTAL + 1))
                    or len(draw_entropy) != TOTAL or entropy.intersection(draw_entropy)):
                raise ValueError(f"The new seed ledger failed verification: {name}")
            entropy.update(draw_entropy)
            checksum = digest(anchor / "seeds.tsv")
            tasks.extend(dict(task_id=len(tasks) + 1, anchor=name, replicate=i) for i in range(1, TOTAL + 1))
        entry.update(status="Ready" if ready else "Observed fit unresolved", seeds=TOTAL if ready else 0,
                     seed_sha256=checksum, cpu_seconds=process_time() - started)
        write(folder / "preparation.tsv", [entry])
    if entries:
        write(output / "new_anchor_manifest.tsv", entries)
    if tasks:
        write(output / "array_task_manifest.tsv", tasks)
    write(output / "preparation_receipt.tsv", [dict(status="Ready", new_anchors=len(entries), array_tasks=len(tasks))])
    print(f"Frozen recovery complete. Prepared {len(entries)} anchors and {len(tasks)} array tasks.", flush=True)


def array_pair(source, output, index):
    manifest = read(output / "array_task_manifest.tsv")
    if not 1 <= index <= len(manifest) or int(manifest[index - 1]["task_id"]) != index:
        raise ValueError("The array index is outside the frozen manifest")
    row = manifest[index - 1]
    run_pair(source, output / "new" / row["anchor"], int(row["replicate"]))


def update_evidence(previous, output, before, after, points, reports, fresh):
    old = {side_key(r): r for r in before}
    new = {side_key(r): r for r in after}
    if any(old[k] != new[k] for k in old.keys() - ELIGIBLE):
        raise ValueError("An out-of-scope endpoint changed")
    records = []
    reviewed = {key for key, row in old.items() if row["status"] == "Unresolved"}
    by_side = defaultdict(list)
    for report in reports:
        p = next(row for row in points if row["anchor"] == report["anchor"])
        relevant = next(k for k in ELIGIBLE if k[0] == p["parameter"] and
                        (float(p["coordinate"]) - float(old[k]["estimate_coordinate"])) * (-1 if k[1] == "Lower" else 1) > TOL)
        by_side[relevant].append(report)
    for row in read(previous / "direction_evidence.tsv"):
        key = side_key(row)
        if key not in reviewed:
            continue
        result = fresh.get(key, {})
        record = dict(row)
        for field in SIDE_KEYS:
            name = "normalized_width" if field == "width" else field
            record[f"before_parallel_round_{name}"] = old[key][field]
            record[f"current_{name}"] = new[key][field]
        record["parallel_round_recovery_anchors"] = "; ".join(p["anchor"] for p in by_side[key])
        record["parallel_round_recovery_decisions"] = "; ".join(p["decision"] for p in by_side[key])
        for field in ("anchor", "fixed_value", "decision", "processed", "verified", "unresolved", "unrun", "exceedances"):
            record[f"parallel_round_{field}"] = result.get(field, "")
        if by_side[key] or result:
            relevant = [p for p in points if p["parameter"] == key[0] and
                        (float(p["coordinate"]) - float(old[key]["estimate_coordinate"])) * (-1 if key[1] == "Lower" else 1) > TOL]
            for label in ("Excluded", "Retained"):
                record[f"{label.lower()}_anchors"] = sum(p["decision"] == label for p in relevant)
            record["inconclusive_anchors"] = sum(p["decision"] not in DECISIVE for p in relevant)
            record["representative_decision"] = next(p["decision"] for p in points if p["anchor"] == record["representative_anchor"])
        records.append(record)
    if len(records) != 15 or {side_key(r) for r in records} != reviewed:
        raise ValueError("The evidence update must cover the 15 previously unresolved directions")
    write(output / "direction_evidence.tsv", records)


def collect(source, stage3, previous, stage3_manifest, previous_manifest, output):
    if (output / "run_receipt.tsv").exists():
        raise ValueError("The parallel round already completed")
    model, base, grid, points, before = load_context(source, stage3, previous, stage3_manifest, previous_manifest)
    recovered = read(output / "after_recovery_tested_values.tsv")
    reports = read(output / "recovery_results.tsv")
    manifest = output / "new_anchor_manifest.tsv"
    entries = read(manifest) if manifest.is_file() else []
    new_points, new_sides = [], {}
    for entry in entries:
        folder = output / "new" / entry["anchor"]
        result, _, reason = collect_pairs(folder, entry, points[0])
        write(folder / "anchor_results.tsv", [result])
        write(folder / "stop_receipt.tsv", [dict(reason=reason)])
        new_points.append(result)
        new_sides[side_key(entry)] = result
    if new_points:
        write(output / "anchor_results.tsv", new_points)
    updated = [*recovered, *new_points]
    after = sides(model, base, grid, updated)
    write(output / "tested_values.tsv", updated)
    write(output / "endpoint_status.tsv", after)
    update_evidence(previous, output, before, after, updated, reports, new_sides)
    planned, = read(output / "preparation_receipt.tsv")
    write(output / "run_receipt.tsv", [dict(
        status="Complete", recovered_anchors=len(reports), recovered_decisions=sum(r["decision"] in DECISIVE for r in reports),
        recovery_starts=sum(int(r["starts"]) for r in reports), new_anchors=len(entries), planned_array_tasks=planned["array_tasks"],
        new_pairs=sum(p["processed"] for p in new_points), new_decisions=sum(p["decision"] in DECISIVE for p in new_points),
        recorded_core_hours=(sum(float(r["cpu_seconds"]) for r in [*reports, *entries]) / 3600
                             + sum(float(p["core_hours"]) for p in new_points)),
        directions_reviewed=15, unresolved_directions=sum(row["status"] == "Unresolved" for row in after),
        buffer_beta_new_pairs=0, mu_hp_new_pairs=0,
    )])
    print("The parallel V7 endpoint round is complete.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="phase", required=True)
    common = ("source", "stage3", "previous", "stage3_manifest", "previous_manifest", "output")
    for phase, fields in (("prepare", ("archive", *common)), ("pair", ("source", "output")), ("collect", common)):
        mode = modes.add_parser(phase)
        for field in fields:
            mode.add_argument(field, type=Path)
    args = parser.parse_args()
    if args.phase == "pair":
        array_pair(args.source, args.output, int(os.environ["SLURM_ARRAY_TASK_ID"]))
    elif args.phase == "prepare":
        prepare(args.source, args.archive, *(getattr(args, field) for field in common[1:]))
    else:
        collect(*(getattr(args, field) for field in common))

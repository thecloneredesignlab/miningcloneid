"""Freeze matched perturbations and allocate the conditional follow-up calls."""

import argparse
import math
from collections import defaultdict
from itertools import pairwise
from pathlib import Path

from records import read, write


ARMS = ("production", "v7")
LOCAL = (0.0025, 0.005, 0.01, 0.02, 0.05, 0.10)
PARTS = {"production": ("growth", "karyotype", "flow"), "v7": ("count", "death", "karyotype", "flow")}


def registry(study, arm):
    base = study / arm / "preflight"
    receipt, = read(base / "receipt.tsv")
    assert receipt["status"] == "Complete" and receipt["phase"] == "preflight"
    return {r["parameter"]: dict(
        center=float(r["center"]), lower=float(r["lower"]), upper=float(r["upper"]),
        transform=r["transform"], scale=float(r.get("scale", 1))
    ) for r in read(base / "parameter_registry.tsv")}


def interpolate(lo, hi, fraction, spec):
    if fraction in (0, 1):
        return lo if fraction == 0 else hi
    if spec["transform"] == "log":
        return math.exp(math.log(lo) + fraction * math.log(hi / lo))
    if spec["transform"] == "log1p":
        width = spec["scale"]
        start, stop = (math.log1p(x / width) for x in (lo, hi))
        return width * math.expm1(start + fraction * (stop - start))
    return lo + fraction * (hi - lo)


def add(values, value, label, spec):
    lo, hi, center = (spec[key] for key in ("lower", "upper", "center"))
    if lo <= value <= hi and not any(math.isclose(value, x, rel_tol=4e-14, abs_tol=0)
                                     for x in (center, *values)):
        values[value] = label


def plan_rows(grouped, phase):
    return [dict(point_id=f"{phase[:1].upper()}{i:03d}_{j:02d}", parameter=name,
                 value=value, purpose=reason)
            for i, (name, values) in enumerate(grouped.items(), 1)
            for j, (value, reason) in enumerate(sorted(values.items()), 1)]


def initial(study, ranges):
    contracts = {arm: registry(study, arm) for arm in ARMS}
    points = defaultdict(list)
    for row in read(ranges):
        if row["readout"] == "joint" and float(row["tolerance_factor"]) == 1:
            points[row["parameter"]].extend(float(row[k]) for k in ("inside_value", "outside_value") if row[k])
    for arm, specs in contracts.items():
        grouped = {}
        for name, spec in specs.items():
            values = {}
            for side in (-1, 1):
                for step in LOCAL:
                    add(values, spec["center"] * (1 + side * step),
                        f"Matched {side * step * 100:+g}% step", spec)
            for step in (0, 0.1, 0.25, 0.5, 0.75, 0.9, 1):
                add(values, interpolate(spec["lower"], spec["upper"], step, spec), "Domain grid", spec)
            prod, v7 = (contracts[key][name] for key in ARMS)
            lo, hi = max(prod["lower"], v7["lower"]), min(prod["upper"], v7["upper"])
            for step in (0.25, 0.75):
                add(values, interpolate(lo, hi, step, prod), "Shared natural value", spec)
            if arm == "v7":
                for value in points[name]:
                    add(values, value, "Archived primary tolerance endpoint", spec)
            assert 0 < len(values) <= 25
            grouped[name] = values
        write(study / "plans" / f"{arm}_scan.tsv", plan_rows(grouped, "scan"))


def evaluated(study, arm, phases):
    results = defaultdict(list)
    for phase in phases:
        directory = study / arm / phase
        if not (directory / "receipt.tsv").is_file():
            continue
        for row in read(directory / "scores.tsv"):
            row.update(value=float(row["value"]), phase=phase)
            results[row["parameter"]].append(row)
    return results


def midpoint_candidates(study, arm, specs, scored, other):
    signatures = defaultdict(list)
    if arm == "production":
        for row in read(study / arm / "scan/passage_days.tsv"):
            signatures[row["point_id"]].append((row["observation_day"], row["propagation_day"]))
        for row in read(study / arm / "preflight/passage_days.tsv"):
            if row["point_id"] == "Base1":
                signatures["Base"].append((row["observation_day"], row["propagation_day"]))
    base, = read(study / arm / "preflight/reference_score.tsv")
    other_arm = next(a for a in ARMS if a != arm)
    other_base, = read(study / other_arm / "preflight/reference_score.tsv")
    result = {}
    for name, spec in specs.items():
        center = spec["center"]
        joined = scored[name] + [dict(base, value=center, status="Verified", point_id="Base")]
        other_percent = {r["purpose"]: r for r in other[name] if r["purpose"].startswith("Matched")}
        intervals = []
        for a, b in pairwise(sorted(joined, key=lambda row: row["value"])):
            if "Verified" not in (a["status"], b["status"]):
                continue
            distance = abs((a["value"] + b["value"]) / 2 - center) / center
            if a["status"] != b["status"]:
                intervals.append((0, distance, a["value"], b["value"], "Feasibility transition"))
                continue
            da, db = (float(r["total"]) - float(base["total"]) for r in (a, b))
            if arm == "production" and signatures[a["point_id"]] != signatures[b["point_id"]]:
                intervals.append((1, distance, a["value"], b["value"], "Production observation or donor day changed"))
            elif min(da, db) < -1e-6 and max(da, db) > 1e-6:
                intervals.append((2, distance, a["value"], b["value"], "Objective change reversed sign"))
            else:
                for row, value in ((a, da), (b, db)):
                    peer = other_percent.get(row.get("purpose"))
                    if (peer and peer["status"] == "Verified" and
                            value * (float(peer["total"]) - float(other_base["total"])) < -1e-10):
                        intervals.append((3, distance, a["value"], b["value"], "Matched steps differ in fit direction"))
                        break
                    swing = sum(abs(float(row[k]) - float(base[k])) for k in PARTS[arm])
                    if swing >= 1e-4 and abs(value) < swing * 0.25:
                        intervals.append((4, distance, a["value"], b["value"], "Objective components offset"))
                        break
        values = {r["value"]: "" for r in scored[name]}
        originals = set(values)
        for side in (-1, 1):
            candidates = [it for it in sorted(intervals)
                          if side * ((it[2] + it[3]) * 0.5 - center) > 0]
            for _, _, lo, hi, reason in candidates[:2]:
                for fraction in (0.25, 0.5, 0.75):
                    add(values, interpolate(lo, hi, fraction, spec), reason, spec)
        result[name] = {x: reason for x, reason in values.items() if x not in originals}
    return result


def refinement(study):
    scored = {arm: evaluated(study, arm, ("scan",)) for arm in ARMS}
    for arm, groups in scored.items():
        grid = {row["point_id"]: row["purpose"] for row in read(study / "plans" / f"{arm}_scan.tsv")}
        for rows in groups.values():
            for row in rows:
                row["purpose"] = grid[row["point_id"]]
    for arm, other in (("production", "v7"), ("v7", "production")):
        points = midpoint_candidates(study, arm, registry(study, arm), scored[arm], scored[other])
        rows = plan_rows(points, "refine")
        if rows:
            assert len(rows) <= 168
            write(study / "plans" / f"{arm}_refine.tsv", rows)


def replay(study):
    for arm in ARMS:
        baseline, = read(study / arm / "preflight/reference_score.tsv")
        specs = registry(study, arm)
        rows = []
        for name, scored in evaluated(study, arm, ("scan", "refine")).items():
            selected = {}
            center = specs[name]["center"]
            feasible = [r for r in scored if r["status"] == "Verified"]
            for side in (-1, 1):
                nearby = [r for r in feasible if side * (r["value"] - center) > 0]
                if nearby:
                    r = min(nearby, key=lambda item: abs(item["value"] / center - (1 + side * 0.05)))
                    selected[r["point_id"]] = (r, "Representative step near the reference")
            if feasible:
                r = max(feasible, key=lambda item: abs(float(item["total"]) - float(baseline["total"])))
                selected[r["point_id"]] = (r, "Largest sampled objective change")
            switching = [r for r in scored if r["status"] != "Verified"]
            if arm == "production":
                switching += [r for r in feasible if int(r["changed_observation_days"] or 0) > 0
                              or int(r["changed_propagation_days"] or 0) > 0]
            if switching:
                r = min(switching, key=lambda item: abs(item["value"] - center))
                selected[r["point_id"]] = (r, "Nearest sampled transition")
            for point, (row, reason) in selected.items():
                rows.append(dict(point_id=point, parameter=name, value=row["value"],
                                 source_phase=row["phase"], purpose=reason))
        assert rows and len(rows) <= 56
        write(study / "plans" / f"{arm}_replay.tsv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("scan", "refine", "replay"))
    parser.add_argument("study", type=Path)
    parser.add_argument("--ranges", type=Path)
    args = parser.parse_args()
    if args.phase == "scan":
        initial(args.study, args.ranges)
    elif args.phase == "refine":
        refinement(args.study)
    else:
        replay(args.study)

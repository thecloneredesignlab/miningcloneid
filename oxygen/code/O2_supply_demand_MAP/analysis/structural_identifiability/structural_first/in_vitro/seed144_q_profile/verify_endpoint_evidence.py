"""Independently verify the counts and geometry in the collected endpoint tables."""

import argparse
import csv
import math
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path


TAIL = 0.05
MC_ERROR = TAIL / 6
BRACKET_WIDTH = 0.005
INCONCLUSIVE = "Inconclusive"
RETAINED = "Retained under working generator"
EXCLUDED = "Excluded under working generator"
QUALIFIED = {"Frozen observed fit", "Rechecked against joint reference"}
FINISHED = {
    "Reference on original domain boundary",
    "Original domain boundary retained",
    "Pointwise bootstrap bracket",
    "Pointwise bootstrap crossings bracketed",
}


def rows(path):
    with path.open(newline="") as file:
        return list(csv.DictReader(file, delimiter="\t"))


def key(row):
    return row["group"], row["point"], row["scenario"]


def close(left, right):
    return math.isclose(float(left), float(right), rel_tol=1e-10, abs_tol=1e-12)


@lru_cache(maxsize=None)
def null_masses(count):
    """Binomial masses at the boundary being tested, independent of R's qbeta."""
    masses = [(1 - TAIL) ** count]
    for hits in range(count):
        masses.append(masses[-1] * (count - hits) / (hits + 1) * TAIL / (1 - TAIL))
    return masses


def tail_decision(count, hits, unresolved):
    masses = null_masses(count)
    extreme = hits + unresolved
    if (1 + extreme) / (count + 1) < TAIL and math.fsum(masses[: extreme + 1]) < MC_ERROR:
        return EXCLUDED
    if (1 + hits) / (count + 1) > TAIL and math.fsum(masses[hits:]) < MC_ERROR:
        return RETAINED
    return INCONCLUSIVE


def verified(row):
    if row["status"] != "Verified pair" or row["nested"] != "TRUE":
        return False
    gap = max(float(row["restricted_gap"]), float(row["unrestricted_gap"]))
    observed = abs(float(row["observed_delta"]))
    delta = float(row["delta"])
    assert close(float(row["restricted"]) - float(row["unrestricted"]), delta), row
    assert delta >= -1e-9, row
    return math.isfinite(delta) and gap <= max(2e-5, min(2e-4, observed * 0.01))


def verify_points(root, reference_q, suffix):
    receipts = defaultdict(dict)
    frozen_seeds = {}
    seed_checks = 0
    for table, role in (("bootstrap_pair_receipts.tsv", "bootstrap"),
                        ("bootstrap_shared_start_pair_receipts.tsv", "bootstrap_bank_review")):
        for row in rows(root / table):
            identity = key(row)
            group = receipts[role, identity]
            replicate = int(row["replicate"])
            assert replicate not in group, (role, identity, replicate)
            group[replicate] = row
            if row["status"] == "Verified pair" and row["group"] != "baseline":
                if identity not in frozen_seeds:
                    profile, point, scenario = identity
                    path = root / "anchors" / profile / f"point_{int(point):03d}" / scenario / "seeds.tsv"
                    frozen_seeds[identity] = {int(r["replicate"]): int(r["seed"]) for r in rows(path)}
                assert int(row["seed"]) == frozen_seeds[identity][replicate], (role, identity, replicate)
                seed_checks += 1
    audits = defaultdict(dict)
    audit_table = root / "joint_reference_pair_checks.tsv"
    if audit_table.is_file():
        for row in rows(audit_table):
            if row["joint_suffix"] == suffix:
                audits[row["role"], key(row)][int(row["replicate"])] = row["new_start_improved"] == "TRUE"
    rechecks = {}
    for row in rows(root / "observed_joint_recheck_summary.tsv"):
        if close(row["baseline_q"], reference_q):
            rechecks[key(row)] = row

    decisions = rows(root / "bootstrap_point_decisions.tsv")
    latest = {}
    bridge_rank = {"count_bridge": 0, "count_bridge_v2": 1, "count_bridge_v3": 2}
    verified_total = 0
    for row in decisions:
        group, point, scenario = key(row)
        role = "bootstrap_bank_review" if row["fit_protocol"] == "Shared start bank" else "bootstrap"
        source = receipts[role, key(row)]
        count = int(row["pairs"])
        observed = float(row["observed_delta"])
        assert count in (199, 399, 799) and max(source) >= count, row
        seen = {i: pair for i, pair in source.items() if i <= count}
        checks = {i: bad for i, bad in audits[role, key(row)].items() if i <= count}
        good = [pair for i, pair in seen.items() if not checks.get(i, False) and verified(pair)]
        hits = sum(float(pair["delta"]) >= observed for pair in good)
        unresolved = count - len(good)
        expected = {"returned": len(seen), "nested_agreeing": len(good), "exceedances": hits,
                    "unresolved": unresolved, "missing_receipts": count - len(seen),
                    "numerically_unresolved": len(seen) - len(good),
                    "joint_pairs_checked": len(checks), "joint_pairs_flagged": sum(checks.values())}
        assert all(int(row[k]) == v for k, v in expected.items()), (row, expected)
        assert row["decision"] == tail_decision(count, hits, unresolved), row
        assert close(row["tail_lower"], (1 + hits) / (count + 1)), row
        assert close(row["tail_upper"], (1 + hits + unresolved) / (count + 1)), row
        if row["generator_status"] in QUALIFIED and scenario in bridge_rank:
            anchor = rows(root / "anchors" / group / f"point_{int(point):03d}" / scenario / "anchor.tsv")[0]
            assert close(anchor["delta_q"], row["frozen_observed_delta"]), row
            if row["generator_status"] == "Frozen observed fit":
                assert close(anchor["baseline_q"], reference_q) and close(float(anchor["Q"]) - reference_q, observed), row
            else:
                assert rechecks[key(row)]["native_replay"] == "TRUE", row
                tolerance = max(2e-5, min(2e-4, abs(observed) * 0.01))
                assert observed >= -1e-9 and float(anchor["Q"]) - (reference_q + observed) <= tolerance + 1e-12, row
        if scenario in bridge_rank:
            rank = bridge_rank[scenario], count
            if (group, point) not in latest or rank > latest[group, point][0]:
                latest[group, point] = rank, row
        verified_total += 1
    return {point: record for point, (_, record) in latest.items()}, verified_total, seed_checks


def verify_directions(root, reference, limits, reference_q, suffix, latest):
    profile = {(r["group"], r["point"]): r for r in rows(root / "profile_points.tsv")}
    qualified = defaultdict(list)
    for point, decision in latest.items():
        if point in profile and not decision["solver_review"] and decision["generator_status"] in QUALIFIED:
            if decision["decision"] in (RETAINED, EXCLUDED):
                p = profile[point]
                qualified[p["target"]].append((float(p["coordinate"]), p["value"], decision["decision"] == RETAINED))
    faces = set()
    for path in (root / "baseline" / ("domain_face_checks" + suffix)).glob("*/*/receipt.tsv"):
        for r in rows(path):
            if r["equivalent"] == "TRUE" and close(r["reference_q"], reference_q):
                faces.add((r["parameter"], r["side"], float(r["value"])))

    endpoints = rows(root / "conditional_endpoint_evidence.tsv")
    observed_crossings = defaultdict(list)
    for row in rows(root / "conditional_crossing_evidence.tsv"):
        observed_crossings[row["parameter"], row["side"]].append(row)
    directions = {(r["parameter"], r["side"]) for r in endpoints}
    assert len(endpoints) == 28 and directions == {(p, side) for p in reference for side in ("Upper", "Lower")}
    statuses = Counter()
    for row in endpoints:
        name, side = row["parameter"], row["side"]
        center = reference[name]
        axis = float(center["normalized"])
        assert close(row["reference"], center["value"]), row
        sign = 1 if side == "Upper" else -1
        points = sorted((p for p in qualified[name] if sign * (p[0] - axis) > 1e-12),
                        key=lambda p: sign * (p[0] - axis))
        points.insert(0, (axis, center["value"], True))
        crossings = [(a, b) for a, b in zip(points, points[1:]) if a[2] != b[2]]
        actual = observed_crossings.pop((name, side), [])
        assert len(crossings) == len(actual), (row, crossings, actual)
        widths = []
        for (a, b), item in zip(crossings, actual):
            width = abs(a[0] - b[0]); widths.append(width)
            assert close(item["inward_value"], a[1]) and close(item["outward_value"], b[1]), item
            assert item["transition"] == ("Exit from retained set" if a[2] else "Re-entry into retained set"), item
            assert close(item["normalized_width"], width), item
            assert (item["precision_met"] == "TRUE") == (width <= BRACKET_WIDTH + 1e-12), item
        edge = limits[name]
        cap = float(edge["upper" if sign == 1 else "lower"])
        if edge["transformed"].startswith("log10_"):
            cap = 10 ** cap
        status = row["status"]
        statuses[status] += 1
        if status == "Reference on original domain boundary":
            assert close(row["retained_value"], cap), row
            assert axis == (1 if sign == 1 else 0) or any(p == name and s == side and close(x, cap) for p, s, x in faces), row
        elif crossings:
            first, second = crossings[0]
            assert close(row["retained_value"], first[1]) and close(row["excluded_value"], second[1]), row
            assert close(row["normalized_width"], widths[0]), row
            if status == "Pointwise bootstrap bracket":
                assert len(crossings) == 1 and widths[0] <= BRACKET_WIDTH + 1e-12, row
            elif status == "Pointwise bootstrap crossings bracketed":
                assert len(crossings) > 1 and all(x <= BRACKET_WIDTH + 1e-12 for x in widths), row
                assert not points[-1][2] or points[-1][0] == (1 if sign == 1 else 0), row
        elif status == "Original domain boundary retained":
            assert points[-1][0] == (1 if sign == 1 else 0) and points[-1][2], row
            assert close(row["retained_value"], cap), row
        else:
            assert status not in FINISHED, row
            if row["retained_value"]:
                assert len(points) > 1 and close(row["retained_value"], points[-1][1]), row
    assert not observed_crossings, observed_crossings
    return statuses


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path)
    parser.add_argument("--require-complete", action="store_true")
    args = parser.parse_args()
    root = args.study
    fit = sorted((root / "baseline").glob("reference_joint_recheck_[0-9][0-9]"))[-1]
    reference_q = float(rows(fit / "receipt.tsv")[0]["best_q"])
    reference = {r["parameter"]: r for r in rows(fit / "reference.tsv")[:14]}
    limits = {r["parameter"]: r for r in rows(root / "preflight/bounds.tsv")}
    latest, point_checks, seed_checks = verify_points(root, reference_q, "_" + fit.name.split("_")[-1])
    status = verify_directions(root, reference, limits, reference_q, "_" + fit.name.split("_")[-1], latest)
    incomplete = sum(n for name, n in status.items() if name not in FINISHED)
    print(f"Verified {point_checks} point decisions and 28 directional records; {incomplete} directions need evidence.")
    print(f"Matched {seed_checks} verified pair receipts to their frozen replicate seeds.")
    for name, n in sorted(status.items()):
        print(f"{n}\t{name}")
    if args.require_complete and incomplete:
        parser.exit(1, "The endpoint analysis is incomplete.\n")


if __name__ == "__main__":
    main()

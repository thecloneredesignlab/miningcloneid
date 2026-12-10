"""Summarize the seed144 and archived V7 sensitivity brackets side by side."""

import argparse
from collections import Counter
from pathlib import Path

from records import read, write


PREDICTION = "Prediction tolerance exceeded"
DOMAIN = "Domain boundary"


def endpoint(label, row, reference, near_bound):
    center = float(reference)
    inside = float(row["inside"])
    outside = float(row["outside"]) if row["outside"] else None
    at_bound = row["reason"] == DOMAIN and near_bound
    inside_pct = 0.0 if at_bound else 100 * (inside - center) / center
    outside_pct = 100 * (outside - center) / center if outside is not None else ""
    return dict(
        parameter=row["parameter"], side=row["side"], reference=label, center=center,
        inside=inside, outside=outside if outside is not None else "",
        inside_pct=inside_pct, outside_pct=outside_pct,
        inside_normalized_delta=abs(float(row["inside_coordinate"]) - float(row["center_coordinate"])),
        bracket_width=row["gap"],
        limit="Starts at domain boundary" if at_bound else row["reason"],
        readout=row["limiting_readout"], sample=row["sample"],
        supply_inside=row["supply_inside"], supply_outside=row["supply_outside"],
        supply_gap=row["supply_gap"], supply_constraint=row["supply_constraint"]
    )


def rank_intervals(rows, prefix):
    for row in rows:
        low, high = abs(row["inside_pct"]), abs(row["outside_pct"])
        better = sum(abs(other["outside_pct"]) < low for other in rows)
        worse = sum(abs(other["inside_pct"]) > high for other in rows)
        row[prefix + "_best"] = better + 1
        row[prefix + "_worst"] = len(rows) - worse


def compare(source, refined, output):
    seed, = read(output / "scan/scan_receipt.tsv")
    if seed["status"] != "Complete":
        raise ValueError("The scan has unresolved directions or failed replays")
    estimates = {row["parameter"]: row for row in read(source / "F16_w1/estimates.tsv")}
    history = {(row["parameter"], row["side"]): row
               for row in read(refined / "refinement_before_after.tsv")}
    original = {(row["parameter"], row["side"]): row for row in read(refined / "ranges.tsv")
                if row["readout"] == "joint" and float(row["tolerance_factor"]) == 1}
    pairs = []
    for s in read(output / "scan/ranges.tsv"):
        key = (s["parameter"], s["side"])
        v = original[key]
        h = history[key]
        est = estimates[key[0]]
        center = float(est["normalized"])
        bound = 0 if key[1] == "Lower" else 1
        archive = dict(v, inside=v["inside_value"], outside=v["outside_value"],
                       center_coordinate=center, gap=v["normalized_gap"], supply_inside=h["supply_inside"],
                       supply_outside=h["supply_outside"], supply_gap=h["supply_gap"],
                       supply_constraint=h["tightest_supply_constraint"] if h["supply_outside"] else "")
        pairs.append((
            endpoint("V7 joint optimum", archive, est["natural"], abs(center - bound) <= 1e-12),
            endpoint("Production seed144", s, s["center"], s["starts_at_bound"] == "True")
        ))
    assert len(pairs) == len(original) == 28
    assert len({(v["parameter"], v["side"]) for v, _ in pairs}) == 28
    rows = [row for pair in pairs for row in pair]
    for row in rows:
        row.update(rank_best="", rank_worst="", common_rank_best="", common_rank_worst="")
    for side in ("Lower", "Upper"):
        for index in (0, 1):
            rank_intervals([pair[index] for pair in pairs
                            if pair[index]["side"] == side and pair[index]["limit"] == PREDICTION], "rank")
            rank_intervals([pair[index] for pair in pairs if pair[index]["side"] == side
                            and all(row["limit"] == PREDICTION for row in pair)], "common_rank")
    write(output / "direction_rankings.tsv", rows)
    comparison = []
    for v, s in pairs:
        relative = "Prediction crossing unavailable for one or both references"
        if v["limit"] == s["limit"] == PREDICTION:
            if abs(s["outside_pct"]) < abs(v["inside_pct"]):
                relative = "Seed144 more sensitive"
            elif abs(v["outside_pct"]) < abs(s["inside_pct"]):
                relative = "V7 more sensitive"
            else:
                relative = "Crossing brackets overlap"
        pair = dict(parameter=v["parameter"], side=v["side"], comparison=relative,
                    limit_changed=(v["limit"], v["readout"]) != (s["limit"], s["readout"]))
        for prefix, row in (("v7_", v), ("seed144_", s)):
            pair.update({prefix + key: value for key, value in row.items()
                         if key not in ("parameter", "side", "reference")})
        comparison.append(pair)
    write(output / "direction_comparison.tsv", comparison)
    counts = Counter((row["reference"], row["limit"], row["readout"]) for row in rows)
    write(output / "limit_counts.tsv", [
        dict(reference=reference, limit=kind, readout=readout, directions=count)
        for (reference, kind, readout), count in sorted(counts.items())
    ])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "refined", "output"):
        parser.add_argument(name, type=Path)
    compare(**vars(parser.parse_args()))

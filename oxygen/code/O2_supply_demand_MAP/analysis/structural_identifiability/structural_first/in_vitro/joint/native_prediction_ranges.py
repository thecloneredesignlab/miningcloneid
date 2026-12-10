"""Extract paired prediction-tolerance ranges from archived forward evaluations."""

import argparse
from collections import Counter, defaultdict
from math import isclose, log1p
from pathlib import Path

from native_score_plan import registry
from records import digest, read, write
from summarize_native_score import coordinate, prediction_audit


RESOLUTION = 0.001
GROWTH = log1p(0.05)
TV = 0.05
V7_LIMITS = {"count": 0.05, "death": 0.02, "karyotype": TV, "flow": TV}
PREDICTION = "Prediction tolerance exceeded"
SUPPLY = "Infeasible donor supply"
AT_BOUND = "Starts at domain boundary"
TO_BOUND = "Domain boundary"
SIDES = (("Lower", -1, "lower"), ("Upper", 1, "upper"))


def numbers_close(a, b):
    return isclose(a, b, rel_tol=1e-12, abs_tol=0)


def tolerance_labels(row, limits):
    if row["status"] != "Verified":
        return []
    return [readout for readout, threshold in limits.items() if float(row[readout]) > threshold]


def production_points(native):
    curves = defaultdict(list)
    day_signatures = defaultdict(list)
    supply_failures = {}
    maxima = {}
    for phase in ("scan", "refine"):
        folder = native / "production" / phase
        rows = read(folder / "scores.tsv")
        expected = {r["point_id"] for r in rows if r["status"] == "Verified"}
        _, audited = prediction_audit("production", folder, set(), expected)
        assert not (maxima.keys() & audited.keys())
        maxima.update(audited)
        for r in read(folder / "passage_days.tsv"):
            day_signatures[r["point_id"]].append((r["segment"], r["observation_day"], r["propagation_day"]))
        path = folder / "donor_failures.tsv"
        if path.is_file():
            supply_failures.update({r["point_id"]: r for r in read(path)})
    for r in read(native / "production/preflight/passage_days.tsv"):
        if r["point_id"] == "Base1":
            day_signatures["Base"].append((r["segment"], r["observation_day"], r["propagation_day"]))

    for r in read(native / "score_and_prediction_changes.tsv"):
        if r["environment"] != "production":
            continue
        sample = r["point_id"]
        point = dict(point_id=sample, value=float(r["value"]), coord=float(r["native_coordinate"]),
                     status=r["status"])
        if point["status"] == "Verified":
            assert len(day_signatures[sample]) == 122
            for kind in ("growth", "karyotype", "flow"):
                predicted = 0.0 if sample == "Base" else float(r[kind + "_max_change"])
                point[kind] = predicted
                point[kind + "_sample"] = r[kind + "_max_sample"]
                if sample != "Base":
                    independently, _ = maxima[sample][kind]
                    assert isclose(predicted, independently, rel_tol=1e-12, abs_tol=1e-12)
        curves[r["parameter"]].append(point)
    assert len(curves) == 14 and sum(len(v) for v in curves.values()) == 382
    assert len(maxima) == 323 and len(supply_failures) == 45
    return curves, day_signatures, supply_failures


def evaluated_side(name, side, direction, bound, spec, probes, days, failures, factor):
    limits = {"growth": GROWTH * factor, "karyotype": TV, "flow": TV}
    center, = (r for r in probes if r["point_id"] == "Base")
    assert numbers_close(center["value"], spec["center"])
    outside_points = sorted((r for r in probes if direction * (r["value"] - center["value"]) > 0),
                            key=lambda r: direction * r["value"])
    good = lambda r: r["status"] == "Verified" and not tolerance_labels(r, limits)
    assert good(center)
    first_index = next((i for i, r in enumerate(outside_points) if not good(r)), len(outside_points))
    inside = outside_points[first_index - 1] if first_index else center
    outside = outside_points[first_index] if first_index < len(outside_points) else None
    bound_value = spec[bound]
    labels = tolerance_labels(outside, limits) if outside else []
    if numbers_close(center["value"], bound_value):
        assert not outside_points
        limit = AT_BOUND
    elif outside:
        limit = PREDICTION if labels else outside["status"]
    elif numbers_close(inside["value"], bound_value):
        limit = TO_BOUND
    else:
        limit = "Scan incomplete"
    width = abs(inside["coord"] - outside["coord"]) if outside else ""
    later_pass = next((r for r in outside_points[first_index + 1:] if good(r)), None)
    last_feasible = center
    first_deficit = None
    for r in outside_points:
        if r["status"] == SUPPLY:
            first_deficit = r
            break
        if r["status"] == "Verified":
            last_feasible = r
    first_fail = failures[first_deficit["point_id"]] if first_deficit else {}

    obs_switched = prop_switched = ""
    if outside and outside["status"] == "Verified":
        pairs = list(zip(days[inside["point_id"]], days[outside["point_id"]], strict=True))
        assert len(pairs) == 122 and all(a[0] == b[0] for a, b in pairs)
        obs_switched = ",".join(a[0] for a, b in pairs if a[1] != b[1])
        prop_switched = ",".join(a[0] for a, b in pairs if a[2] != b[2])

    flags = []
    if limit not in (AT_BOUND, TO_BOUND):
        if limit == SUPPLY:
            flags.append("Prediction/supply order unresolved")
        if len(labels) > 1:
            flags.append("Competing readout crossings")
        if obs_switched or prop_switched:
            flags.append("Production day switch in bracket")
        if later_pass:
            flags.append("Sampled reentry after first failure")
        if limit == "Scan incomplete":
            flags.append("Neither first failure nor domain bound reached")
        if outside and limit not in (PREDICTION, SUPPLY):
            flags.append("Unverified outside evaluation")
        priority = "High" if flags else ""
        if width != "" and width > RESOLUTION + 1e-12:
            flags.append("Bracket wider than 0.001")
            priority = priority or "Standard"
    else:
        priority = ""
    return dict(
        environment="seed144", parameter=name, side=side, growth_factor=factor,
        growth_tolerance=limits["growth"], center=center["value"], inside=inside["value"],
        outside=outside["value"] if outside else "",
        percent_change=100 * (inside["value"] / center["value"] - 1) if limit != AT_BOUND else 0,
        inside_coordinate=inside["coord"], outside_coordinate=outside["coord"] if outside else "",
        bracket_width=width,
        inside_point=inside["point_id"], outside_point=outside["point_id"] if outside else "",
        limit=limit, readouts=",".join(labels),
        trigger_samples=",".join(outside[k + "_sample"] for k in labels),
        trigger_changes=",".join(f"{outside[k]:.12g}" for k in labels),
        supply_inside=last_feasible["value"] if first_deficit else "",
        supply_outside=first_deficit["value"] if first_deficit else "",
        supply_parent=first_fail.get("parent_segment", ""), supply_constraint=first_fail.get("failed_child", ""),
        observation_day_switches=obs_switched, propagation_day_switches=prop_switched,
        reentry_value=later_pass["value"] if later_pass else "",
        refinement_priority=priority, refinement_reasons="; ".join(flags),
    )


def archived_v7(refined, specs):
    saved, = read(refined / "run_receipt.tsv")
    assert saved["status"] == "Complete" and int(saved["parameters"]) == 14
    endpoints = {(r["parameter"], r["side"]): r for r in read(refined / "ranges.tsv")
                 if r["readout"] == "joint" and float(r["tolerance_factor"]) == 1}
    details = {(r["parameter"], r["side"]): r for r in read(refined / "refinement_before_after.tsv")}
    probes = {(r["parameter"], float(r["coordinate"])): r for r in read(refined / "point_summary.tsv")}
    replays = {(r["parameter"], r["side"], r["endpoint"]): r for r in read(refined / "endpoint_replay.tsv")}
    assert len(endpoints) == 28 and set(endpoints) == set(details)
    for (name, side), r in endpoints.items():
        d = details[name, side]
        assert [r[k] for k in ("inside_value", "outside_value", "reason")] == [
            d[k] for k in ("refined_inside", "refined_outside", "refined_reason")]
        center = specs[name]["center"]
        x = float(r["inside_value"])
        inside = probes[name, float(r["inside_coordinate"])]
        assert inside["status"] == "Verified" and not tolerance_labels(inside, V7_LIMITS)
        at_bound = abs(coordinate(center, specs[name]) - (0 if side == "Lower" else 1)) <= 1e-12
        limit = AT_BOUND if at_bound and not r["outside_value"] else r["reason"]
        assert (x <= center or numbers_close(x, center)) if side == "Lower" else (
            x >= center or numbers_close(x, center))
        width = r["normalized_gap"]
        outside = probes[name, float(r["outside_coordinate"])] if r["outside_coordinate"] else None
        labels = tolerance_labels(outside, V7_LIMITS) if outside else []
        if outside:
            assert outside["status"] == "Verified" and labels and width and float(width) <= RESOLUTION + 1e-12
            assert replays[name, side, "Inside"]["passed"] == replays[name, side, "Outside"]["passed"] == "True"
        row = dict(
            environment="v7", parameter=name, side=side, growth_factor="", growth_tolerance="",
            center=center, inside=x, outside=r["outside_value"],
            percent_change=0 if limit == AT_BOUND else 100 * (x / center - 1),
            inside_coordinate=r["inside_coordinate"], outside_coordinate=r["outside_coordinate"],
            bracket_width=width, inside_point="", outside_point="", limit=limit, readouts=",".join(labels),
            trigger_samples=",".join(outside[k + "_sample"] for k in labels),
            trigger_changes=",".join(f"{float(outside[k]):.12g}" for k in labels),
            supply_inside=d["supply_inside"], supply_outside=d["supply_outside"],
            supply_parent="", supply_constraint=d["tightest_supply_constraint"],
            observation_day_switches="", propagation_day_switches="", reentry_value="",
            refinement_priority="", refinement_reasons="",
        )
        if len(labels) > 1:
            row["refinement_priority"] = "High"
            row["refinement_reasons"] = "Competing readout crossings"
        yield row


def identity(row):
    return row["limit"], row["readouts"]


def extend_production(curves, days, failures, seeds, folder):
    scores = read(folder / "scores.tsv")
    expected = {r["point_id"] for r in scores if r["status"] == "Verified"}
    _, independent = prediction_audit("production", folder, set(), expected)
    for row in read(folder / "passage_days.tsv"):
        days[row["point_id"]].append((row["segment"], row["observation_day"], row["propagation_day"]))
    path = folder / "donor_failures.tsv"
    if path.exists():
        failures.update({r["point_id"]: r for r in read(path)})
    for row in scores:
        status = row["status"]
        if status not in ("Verified", SUPPLY):
            continue
        key, name, value = row["point_id"], row["parameter"], float(row["value"])
        point = dict(point_id=key, value=value, coord=coordinate(value, seeds[name]), status=status)
        if status == "Verified":
            assert len(days[key]) == 122
            for kind in ("growth", "karyotype", "flow"):
                point[kind], point[kind + "_sample"] = independent[key][kind]
        else:
            assert key in failures
        curves[name].append(point)
    return len(expected), sum(r["status"] == SUPPLY for r in scores)


def build(native, refined, output, supplement=None):
    output.mkdir(parents=True, exist_ok=True)
    seeds = registry(native, "production")
    v7 = {(r["parameter"], r["side"]): r for r in archived_v7(refined, registry(native, "v7"))}
    curves, days, failures = production_points(native)
    new_valid = new_infeasible = new_calls = 0
    if supplement is not None:
        accounting = read(supplement / "forward_accounting.tsv")
        audit = read(supplement / "endpoint_replay_audit.tsv")
        assert len(audit) == 42 and all(r["passed"] == "True" for r in audit)
        new_calls = sum(int(r["calls"]) for r in accounting)
        assert 0 < new_calls <= 200
        new_valid, new_infeasible = extend_production(
            curves, days, failures, seeds, supplement / "production/endpoint_solver")
    primary, alternative, paired, brackets, checks = [], [], [], [], []
    for name, spec in seeds.items():
        for side, direction, bound in SIDES:
            v = v7[name, side]
            values = [evaluated_side(name, side, direction, bound, spec, curves[name], days, failures, factor)
                      for factor in (0.5, 1.0, 2.0)]
            main = values[1]
            changes = any(identity(a) != identity(main) for a in values)
            for row in values:
                row["limit_changes_across_growth_tolerances"] = changes
                alternative.append(row)
            v["limit_changes_across_growth_tolerances"] = ""
            primary.extend((v, main))
            for row in (v, main):
                if row["refinement_priority"]:
                    brackets.append(row)
            compare = dict(parameter=name, side=side, **{
                prefix + "_" + key: row[key] for prefix, row in (("v7", v), ("seed144", main))
                for key in ("center", "inside", "outside", "limit", "readouts", "refinement_priority")
            })
            if supplement is not None:
                compare["seed144_day_switch"] = bool(main["observation_day_switches"] or
                                                     main["propagation_day_switches"])
            paired.append(compare)
    assert len(primary) == 56 and len(alternative) == 84 and len(paired) == 28
    write(output / "directional_ranges.tsv", primary)
    by_name = {name: dict(parameter=name) for name in seeds}
    for row in primary:
        group = by_name[row["parameter"]]
        environment = row["environment"]
        side = row["side"].lower()
        group[environment + "_center"] = row["center"]
        for field in ("inside", "outside", "percent_change", "limit", "readouts", "refinement_priority"):
            group[f"{environment}_{side}_{field}"] = row[field]
    write(output / "parameter_ranges.tsv", by_name.values())
    write(output / "seed144_growth_tolerance_checks.tsv", alternative)
    write(output / "paired_plot_input.tsv", paired)
    write(output / "refinement_candidates.tsv", brackets)
    for environment in ("seed144", "v7"):
        counts = Counter((r["limit"], r["readouts"]) for r in primary if r["environment"] == environment)
        for (limit, readouts), n in sorted(counts.items()):
            checks.append(dict(environment=environment, limit=limit, readouts=readouts, directions=n))
    write(output / "limit_counts.tsv", checks)
    write(output / "receipt.tsv", [dict(
        production_verified_points=323 + new_valid, production_infeasible_points=45 + new_infeasible,
        primary_sides=len(primary),
        seed144_growth_sensitivity_sides=len(alternative), refinement_candidates=len(brackets),
        new_forward_calls=new_calls, native_scan_sha256=digest(native / "score_and_prediction_changes.tsv"),
        v7_ranges_sha256=digest(refined / "ranges.tsv")
    )])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("native", "refined", "output"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--supplement", type=Path)
    build(**vars(parser.parse_args()))

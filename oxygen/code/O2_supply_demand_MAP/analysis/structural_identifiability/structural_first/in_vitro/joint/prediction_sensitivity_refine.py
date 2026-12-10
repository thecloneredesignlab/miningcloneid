"""Refine V7's archived one-mechanism prediction and supply brackets."""

import argparse
import csv
import gzip
from pathlib import Path
from shutil import copyfile

import numpy as np

from prediction_sensitivity import (
    EvaluationLimit, Forward, TOLERANCES, allowed, changes, fixed_vector,
    measure_fields, observations, peak_fields, sample_manifest, summarize_ranges,
    verified_baseline,
)
from records import digest, read, write
from support_bootstrap import load_vector, open_culture


TARGET = 0.001
RESERVE_TARGET = 0.0005
LIMIT = 1011
CAPS = {"Validation": 24, "Donor supply": 160, "Prediction tolerance": 100,
        "Domain boundary": 0, "Endpoint replay": 80, "Conditional reserve": 200, "Unallocated": 447}
SUPPLY = "Infeasible donor supply"
VERIFIED = "Verified"
TOLERANCE = "Prediction tolerance exceeded"
DOMAIN = "Domain boundary"


def in_tolerance(point):
    return allowed(point, "joint", 1)


def within_supply(point):
    return point["status"] == VERIFIED


def ordered(bank, spec):
    start, stop = (float(spec[key]) for key in ("inside_coordinate", "outside_coordinate"))
    limit = sorted((start, stop))
    return [bank[x] for x in sorted(bank, reverse=spec["side"] == "Lower")
            if limit[0] <= x <= limit[1]]


def bracket(rows, accepts):
    inside = rows[0]
    if not accepts(inside):
        raise ArithmeticError("The frozen inner endpoint no longer satisfies its condition")
    for outside in rows[1:]:
        if not accepts(outside):
            return inside, outside
        inside = outside
    return inside, None


def gap(pair):
    inside, outside = pair
    return abs(inside["coordinate"] - outside["coordinate"]) if outside else 0.0


def exceeded(point):
    if point is None or point["status"] != VERIFIED:
        return []
    return [kind for kind, tolerance in TOLERANCES.items() if point[kind] > tolerance]


def reentry(rows):
    seen_outside = False
    for row in rows:
        if not in_tolerance(row):
            seen_outside = True
        elif seen_outside:
            return True
    return False


def reserve_reason(rows):
    joint = bracket(rows, in_tolerance)
    supply = bracket(rows, within_supply)
    reasons = []
    if len(exceeded(joint[1])) > 1:
        reasons.append("Competing readout tolerance crossings")
    if reentry(rows):
        reasons.append("Sampled return to tolerance within the original bracket")
        if joint[1] is not None and supply[1] is not None:
            a, b = (sorted((inside["coordinate"], outside["coordinate"]))
                    for inside, outside in (joint, supply))
            if min(a[1], b[1]) > max(a[0], b[0]) and joint[1]["status"] == VERIFIED:
                reasons.append("Overlapping prediction and supply brackets")
    return "; ".join(reasons)


def native_endpoint_matches(model, base, name, point):
    _, native = fixed_vector(model, base, model.par.indices[name], point["coordinate"])
    return native == point["value"]


def load_banks(model, previous):
    banks = {name: {} for name in model.par.names[:14]}
    for row in read(previous / "point_summary.tsv"):
        for k in ("coordinate", "value", "donor_margin", *TOLERANCES):
            if row[k] != "":
                row[k] = float(row[k])
        row["supply_constraint"] = ""
        bank = banks[row["parameter"]]
        if row["coordinate"] in bank:
            raise ValueError("Duplicate archived sensitivity coordinate")
        bank[row["coordinate"]] = row
    return banks


def check_domain(model, base, banks, spec):
    name = spec["parameter"]
    endpoint = 0.0 if spec["side"] == "Lower" else 1.0
    point = banks[name][endpoint]
    if (float(spec["inside_coordinate"]) != endpoint or not in_tolerance(point)
            or not native_endpoint_matches(model, base, name, point)):
        raise ValueError(f"Archived domain endpoint failed validation: {name} {spec['side']}")


def evaluate_point(forward, base, reference, labels, name, coordinate, writer=None):
    model = forward.model
    x, value = fixed_vector(model, base, model.par.indices[name], coordinate)
    status, margin, details = forward.evaluate(x)
    point = dict(parameter=name, coordinate=coordinate, value=value, status=status, donor_margin=margin)
    point.update(dict.fromkeys(measure_fields(), ""))
    index = forward.supply_index
    point["supply_constraint"] = f"S{index + 1:03d}" if index is not None else ""
    if details is None:
        return point
    try:
        predicted = observations(model, details)
    except ArithmeticError:
        point["status"] = "Numerical failure"
        return point
    delta = changes(reference, predicted)
    point.update(peak_fields(delta, labels))
    if writer is not None:
        for kind, values in delta.items():
            scalar = reference[kind].ndim == 1
            for i, diff in enumerate(values):
                writer.writerow(dict(parameter=name, coordinate=coordinate, value=value, readout=kind,
                    sample=labels[kind][i], baseline=float(reference[kind][i]) if scalar else "",
                    prediction=float(predicted[kind][i]) if scalar else "", change=float(diff)))
    return point


def refine_bracket(bank, spec, accepts, resolution, evaluate):
    while True:
        pair = bracket(ordered(bank, spec), accepts)
        inside, outside = pair
        if outside is None or outside["status"] == "Numerical failure" or gap(pair) <= resolution:
            return pair
        coordinate = (inside["coordinate"] + outside["coordinate"]) * 0.5
        bank[coordinate] = evaluate(spec, coordinate)


def refine_direction(bank, spec, resolution, evaluate):
    _, outside = refine_bracket(bank, spec, in_tolerance, resolution, evaluate)
    if spec["reason"] == SUPPLY or (outside is not None and outside["status"] == SUPPLY):
        refine_bracket(bank, spec, within_supply, resolution, evaluate)


def replay_endpoints(specs, banks, evaluate):
    checks = []
    for spec in specs:
        name = spec["parameter"]
        for role, point in zip(("Inside", "Outside"), bracket(ordered(banks[name], spec), in_tolerance)):
            if point is None:
                continue
            replay = evaluate(spec, point["coordinate"])
            same = replay["status"] == point["status"] and replay["value"] == point["value"]
            prediction_error = max((abs(replay[k] - point[k]) for k in TOLERANCES
                                    if replay[k] != "" and point[k] != ""), default=0.0)
            margin_error = (abs(replay["donor_margin"] - point["donor_margin"])
                            if replay["donor_margin"] != "" and point["donor_margin"] != "" else 0.0)
            same &= prediction_error <= 1e-10 and margin_error <= 1e-10
            checks.append(dict(parameter=name, side=spec["side"], endpoint=role, value=point["value"],
                status=point["status"], prediction_error=prediction_error, margin_error=margin_error,
                replayed_donor_margin=replay["donor_margin"],
                replayed_tightest_constraint=replay["supply_constraint"], passed=same))
    return checks


def compare_ranges(original, updated, banks, released, replays):
    primary = {(r["parameter"], r["side"]): r for r in updated
               if r["tolerance_factor"] == 1 and r["readout"] == "joint"}
    replay_index = {(r["parameter"], r["side"], r["endpoint"]): r for r in replays}
    result = []
    for spec in original:
        key = spec["parameter"], spec["side"]
        final = primary[key]
        name, side = key
        reservation = released.get(key, "")
        resolution = RESERVE_TARGET if reservation else TARGET
        causes = ""
        supply_inside = supply_outside = supply_gap = margin = constraint = ""
        if spec["reason"] != DOMAIN:
            rows = ordered(banks[name], spec)
            inside, outside = bracket(rows, in_tolerance)
            candidates = exceeded(outside)
            causes = ", ".join(candidates)
            if len(candidates) > 1 or reentry(rows):
                final["reason"] = "First limit unresolved at sampled resolution"
                final["limiting_readout"] = causes
                final["sample"] = ", ".join(outside[k + "_sample"] for k in candidates)
            s_in, s_out = bracket(rows, within_supply)
            if s_out and s_out["status"] == SUPPLY:
                supply_inside, supply_outside = s_in["value"], s_out["value"]
                supply_gap, margin, constraint = gap((s_in, s_out)), s_out["donor_margin"], s_out["supply_constraint"]
            replay = replay_index.get((name, side, "Outside"))
            if replay and final["reason"] == SUPPLY:
                constraint = replay["replayed_tightest_constraint"]
        else:
            assert final["reason"] == DOMAIN
        result.append(dict(
            parameter=name, side=side, previous_inside=spec["inside_value"], previous_outside=spec["outside_value"],
            previous_gap=spec["normalized_gap"], previous_reason=spec["reason"], previous_readout=spec["limiting_readout"],
            refined_inside=final["inside_value"], refined_outside=final["outside_value"],
            refined_gap=final["normalized_gap"], refined_reason=final["reason"], refined_readout=final["limiting_readout"],
            refined_sample=final["sample"], readouts_exceeding_at_first_outside=causes,
            supply_inside=supply_inside, supply_outside=supply_outside, supply_gap=supply_gap,
            supply_outside_margin=margin, tightest_supply_constraint=constraint,
            reserve_reason=reservation, target_resolution=resolution if spec["reason"] != DOMAIN else "",
        ))
    return result


def run(source, bootstrap, previous, output):
    output.mkdir(parents=True, exist_ok=False)
    if sum(CAPS.values()) != LIMIT:
        raise AssertionError("Refinement allocation does not match the authorized budget")
    old, = read(previous / "run_receipt.tsv")
    model = open_culture(source)
    baseline = source / "F16_w1/baseline/best.tsv"
    if int(old["evaluation_limit"]) - int(old["total_evaluations_upper_bound"]) != LIMIT:
        raise ValueError("The original evaluation receipt leaves a different budget")
    if digest(baseline) != old["baseline_sha256"]:
        raise ValueError("The V7 baseline vector differs from the original sensitivity sweep")
    base = load_vector(model, baseline)
    forward = Forward(model, CAPS["Validation"])
    reference, checks, flow_hash = verified_baseline(forward, source, bootstrap, base)
    labels, manifest = sample_manifest(model)
    original_manifest = read(previous / "sample_index.tsv")
    if manifest != original_manifest or flow_hash != old["measured_flow_sha256"]:
        raise ValueError("The sampled observation map differs from the original sweep")
    banks = load_banks(model, previous)
    if sum(map(len, banks.values())) != int(old["evaluated_points"]):
        raise ValueError("Incomplete archived probe ledger")
    original = [r for r in read(previous / "ranges.tsv")
                if r["readout"] == "joint" and float(r["tolerance_factor"]) == 1]
    domains = [r for r in original if r["reason"] == DOMAIN]
    supply = [r for r in original if r["reason"] == SUPPLY]
    tolerance = [r for r in original if r["reason"] == TOLERANCE]
    if (len(domains), len(supply), len(tolerance)) != (8, 6, 14):
        raise ValueError("The registered allocation does not match the archived directions")
    for spec in domains:
        check_domain(model, base, banks, spec)
    for spec in supply + tolerance:
        name = spec["parameter"]
        for point in ordered(banks[name], spec):
            if not native_endpoint_matches(model, base, name, point):
                raise ValueError(f"Archived parameter coordinates do not decode exactly: {name}")
    for label in ("Eight archived domain endpoints", "Twenty archived bracket coordinate mappings"):
        checks.append(dict(check=label, error=0, tolerance=0, passed=True))
    write(output / "validation.tsv", checks)
    if not all(r["passed"] for r in checks):
        raise ArithmeticError("Baseline validation failed")
    print("Baseline, sample identities, and all archived bracket coordinates verified", flush=True)

    initial = dict(forward.calls)
    budget = {}
    attempts = []
    released = {}
    sample_path = output / "sample_changes.tsv.gz"
    copyfile(previous / sample_path.name, sample_path)

    def stage(phase, operation):
        start = dict(forward.calls)
        forward.limit = sum(start.values()) + CAPS[phase]
        try:
            operation()
            status = "Complete"
        except EvaluationLimit:
            status = "Phase evaluation limit reached"
        budget[phase] = dict(status=status, supply=forward.calls["supply"] - start["supply"],
                             prediction=forward.calls["prediction"] - start["prediction"])

    with gzip.open(sample_path, "at", newline="") as stream:
        fields = ("parameter", "coordinate", "value", "readout", "sample", "baseline", "prediction", "change")
        writer = csv.DictWriter(stream, fields, delimiter="\t", lineterminator="\n")

        def scan_phase(phase, specs, resolution):
            def evaluate(spec, coordinate):
                row = evaluate_point(forward, base, reference, labels, spec["parameter"], coordinate, writer)
                attempts.append(dict(**row, side=spec["side"], phase=phase))
                return row

            def operation():
                for spec in sorted(specs, key=lambda r: -float(r["normalized_gap"])):
                    refine_direction(banks[spec["parameter"]], spec, resolution, evaluate)
                    print(f'{phase}: {spec["parameter"]} {spec["side"].lower()} refined', flush=True)

            stage(phase, operation)

        scan_phase("Donor supply", supply, TARGET)
        scan_phase("Prediction tolerance", tolerance, TARGET)
        ambiguous = []
        for spec in supply + tolerance:
            name = spec["parameter"]
            reason = reserve_reason(ordered(banks[name], spec))
            if reason:
                released[name, spec["side"]] = reason
                ambiguous.append(spec)
        if ambiguous:
            scan_phase("Conditional reserve", ambiguous, RESERVE_TARGET)

    replays = []

    def replay():
        replays.extend(replay_endpoints(supply + tolerance, banks,
            lambda spec, x: evaluate_point(forward, base, reference, labels, spec["parameter"], x)))

    stage("Endpoint replay", replay)
    write(output / "endpoint_replay.tsv", replays)
    if len(replays) != 40 or not all(r["passed"] for r in replays):
        raise ArithmeticError("Independent endpoint replay did not validate all 20 brackets")

    rows = [bank[k] for bank in banks.values() for k in sorted(bank)]
    updated = [r for name, bank in banks.items()
               for r in summarize_ranges(bank, float(base[model.par.indices[name]]))]
    comparison = compare_ranges(original, updated, banks, released, replays)
    write(output / "point_summary.tsv", rows)
    write(output / "ranges.tsv", updated)
    write(output / "new_probes.tsv", attempts)
    write(output / "refinement_before_after.tsv", comparison)
    copyfile(previous / "sample_index.tsv", output / "sample_index.tsv")
    copyfile(previous / "matched_comparison.tsv", output / "matched_comparison.tsv")
    budget["Validation"] = dict(status="Complete", **initial)
    budget_rows = [
        dict(phase=phase, cap=cap, **budget.get(phase, dict(status="Not released", supply=0, prediction=0)))
        for phase, cap in CAPS.items()
    ]
    write(output / "refinement_budget.tsv", budget_rows)
    total = sum(forward.calls.values())
    if total != sum(r["supply"] + r["prediction"] for r in budget_rows) or total > LIMIT:
        raise AssertionError("Refinement evaluation accounting failed")
    widths = [r for r in comparison if r["refined_gap"] != "" and r["target_resolution"] != ""]
    complete = all(float(r["refined_gap"]) <= float(r["target_resolution"]) for r in widths)
    write(output / "run_receipt.tsv", [dict(
        status="Complete" if complete else "Some bracket widths remain above target",
        parameters=len(banks), evaluated_points=len(rows), new_points=len(attempts),
        forward_evaluations=total, prediction_evaluations=forward.calls["prediction"],
        supply_evaluations=forward.calls["supply"], prior_evaluation_upper_bound=old["total_evaluations_upper_bound"],
        total_evaluations_upper_bound=total + int(old["total_evaluations_upper_bound"]),
        evaluation_limit=old["evaluation_limit"], independent_evaluation_limit=LIMIT,
        resolution=TARGET, reserve_resolution=RESERVE_TARGET, reserve_directions=len(released),
        baseline_sha256=old["baseline_sha256"], measured_flow_sha256=flow_hash,
        previous_point_summary_sha256=digest(previous / "point_summary.tsv"),
        previous_ranges_sha256=digest(previous / "ranges.tsv"),
    )])
    print(f"Recorded {len(attempts)} new probes and {total} additional forward evaluations", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "bootstrap", "previous", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    run(*(getattr(args, name).resolve() for name in ("source", "bootstrap", "previous", "output")))

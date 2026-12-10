"""Sweep one V7 mechanism at a time with all other parameters fixed."""

import argparse
import csv
import gzip
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

import numpy as np

from audit import independent
from records import digest, read, write
from support_bootstrap import load_vector, open_culture


TOLERANCES = {"count": 0.05, "death": 0.02, "karyotype": 0.05, "flow": 0.05}
MULTIPLIERS = (0.5, 1.0, 2.0)
RESOLUTION = 0.005
PILOT = ("p_misseg", "buffer_beta")
MATCHED = ("001_p_misseg", "002_buffer_beta", "b025_2_p_misseg", "b002_1_buffer_beta")


class EvaluationLimit(Exception):
    """The shared forward-evaluation allowance has been used."""


class Forward:
    def __init__(self, model, limit):
        self.model = model
        self.limit = limit
        self.calls = {"supply": 0, "prediction": 0}
        self.supply_index = None

    def evaluate(self, x):
        # Reserve two calls so the cap cannot leave a point half evaluated.
        if sum(self.calls.values()) + 2 > self.limit:
            raise EvaluationLimit
        margin = ""
        self.supply_index = None
        try:
            self.calls["supply"] += 1
            supply, _ = self.model.supply(x)
            if len(supply) != 110 or not np.isfinite(supply).all():
                raise ArithmeticError("Nonfinite or incomplete donor-supply check")
            self.supply_index = int(np.argmin(supply))
            margin = float(supply[self.supply_index])
            if margin < 0:
                return "Infeasible donor supply", margin, None
            self.calls["prediction"] += 1
            _, details = self.model.evaluate(x, 16)
            return "Verified", margin, details
        except ArithmeticError:
            return "Numerical failure", margin, None


def observations(model, details):
    linked = np.array([r["series"] == "linked" for r in model.flows])
    groups = {
        "count": details["visible"],
        "death": details["conditional"],
        "karyotype": details["kary"],
        "flow": details["profiles"][linked],
    }
    for kind, values in groups.items():
        if not np.isfinite(values).all() or np.any(values < 0):
            raise ArithmeticError(f"Invalid {kind} prediction")
        if values.ndim == 2 and not np.allclose(values.sum(axis=1), 1, atol=1e-12, rtol=0):
            raise ArithmeticError(f"Unnormalized {kind} distribution")
    if min(groups["count"]) <= 0 or max(groups["death"]) > 1:
        raise ArithmeticError("Invalid count or death prediction")
    return groups


def sample_manifest(model):
    records = read(model.data / "events.tsv")
    graph = read(model.data / "passages.tsv")
    passages = {r["passage_id"]: (i, r) for i, r in enumerate(graph, 1)}
    by_event = {r["event"]: r for r in records if r["modality"] == "corrected_count"}
    groups = {
        "count": model.events,
        "death": [model.events[i] for i in model.dr],
        "karyotype": [model.events[i] for i in model.kr],
        "flow": [r["event"] for r in model.flows if r["series"] == "linked"],
    }
    sizes = (225, 195, 6, 16)
    if tuple(map(len, groups.values())) != sizes:
        raise ValueError("The readout sample manifest does not match V7")
    labels = {}
    rows = []
    for kind, events in groups.items():
        labels[kind] = [f"{kind[0].upper()}{i:03d}" for i in range(1, len(events) + 1)]
        for label, event in zip(labels[kind], events):
            record = by_event[event]
            index, passage = passages[record["passage"]]
            rows.append(dict(readout=kind, sample=label, passage=f"P{index:03d}",
                             model_day=record["model_day"], cohort=passage["cohort"],
                             oxygen_pct=passage["oxygen_pct"]))
    return labels, rows


def changes(reference, observed):
    return {
        "count": observed["count"] / reference["count"] - 1,
        "death": observed["death"] - reference["death"],
        "karyotype": 0.5 * np.abs(observed["karyotype"] - reference["karyotype"]).sum(axis=1),
        "flow": 0.5 * np.abs(observed["flow"] - reference["flow"]).sum(axis=1),
    }


def peak_fields(delta, labels):
    result = {}
    for kind, values in delta.items():
        i = int(np.argmax(np.abs(values)))
        result[kind] = abs(float(values[i]))
        result[kind + "_sample"] = labels[kind][i]
    return result


def measure_fields():
    return [field for kind in TOLERANCES for field in (kind, kind + "_sample")]


def verified_baseline(forward, source, bootstrap, x):
    model = forward.model
    best = read(source / "F16_w1/baseline/best.tsv")[0]
    status, margin, details = forward.evaluate(x)
    again, _, replay = forward.evaluate(x.copy())
    if status != "Verified" or again != "Verified":
        raise ArithmeticError("The unrestricted V7 baseline is not feasible")
    primary = observations(model, details)
    repeated = observations(model, replay)
    independent_score = independent(model, x, 16, 1, details)
    checks = []

    def check(label, error, tolerance):
        checks.append(dict(check=label, error=error, tolerance=tolerance, passed=error <= tolerance))

    check("Baseline score versus archive", abs(sum(independent_score.values()) - float(best["loss"])), 1e-6)
    for kind, score in independent_score.items():
        check(f"{kind} score against archive", abs(score - float(best[kind])), 1e-6)
        check(f"{kind} independently scored", abs(score - details["parts"][kind]), 1e-6)
    for kind, values in changes(primary, repeated).items():
        check(f"{kind} repeated forward prediction", float(np.abs(values).max()), 1e-12)
    fixed_design = read(bootstrap / "anchors/001_p_misseg/design.tsv")[0]
    flow_hash = sha256(model.mass.tobytes()).hexdigest()
    check("Measured flow mass hash", int(flow_hash != fixed_design["flow_hash"]), 0)
    archived = read(source / "F16_w1/predictions.tsv")
    keys = [(r["sample"], r["event"], float(v)) for r in model.flows for v in model.grid]
    if keys != [(r["sample"], r["event"], float(r["ploidy"])) for r in archived]:
        raise ValueError("Archived flow prediction keys do not match the active model")
    check("Archived flow prediction bins", float(np.max(np.abs(
        details["profiles"].ravel() - np.array([float(r["predicted_mass"]) for r in archived])
    ))), 1e-9)
    check("Baseline donor supply", max(0.0, -margin), 0)
    return primary, checks, flow_hash


def fixed_vector(model, base, index, coordinate):
    point = base.copy()
    point[index] = coordinate
    natural, _ = model.par.unpack(point)
    native_base, _ = model.par.unpack(base)
    slot = model.par.slots[index]
    if not np.array_equal(np.delete(point, index), np.delete(base, index)):
        raise AssertionError("Another normalized parameter changed")
    if not np.array_equal(np.delete(natural, slot), np.delete(native_base, slot)):
        raise AssertionError("Another native mechanism or observation parameter changed")
    return point, float(natural[slot])


def allowed(point, group, factor):
    if point["status"] != "Verified":
        return False
    kinds = TOLERANCES if group == "joint" else (group,)
    return all(point[k] <= TOLERANCES[k] * factor for k in kinds)


def crossings(points):
    for left, right in pairwise(sorted(points)):
        if right - left <= RESOLUTION or any(points[x]["status"] != "Verified" for x in (left, right)):
            continue
        if any(
            allowed(points[left], group, factor) != allowed(points[right], group, factor)
            for group in TOLERANCES for factor in MULTIPLIERS
        ):
            yield (left + right) / 2


def summarize_ranges(points, center):
    results = []
    coordinates = sorted(points)
    start = coordinates.index(center)
    for factor in MULTIPLIERS:
        for group in (*TOLERANCES, "joint"):
            for side, direction in (("Lower", -1), ("Upper", 1)):
                idx = start
                while 0 <= idx + direction < len(coordinates):
                    if not allowed(points[coordinates[idx + direction]], group, factor):
                        break
                    idx += direction
                last = points[coordinates[idx]]
                next_idx = idx + direction
                outside = points[coordinates[next_idx]] if 0 <= next_idx < len(coordinates) else None
                kind = ""
                if outside is None:
                    domain = 0.0 if direction < 0 else 1.0
                    reason = "Domain boundary" if last["coordinate"] == domain else "Scan incomplete"
                elif outside["status"] != "Verified":
                    reason = outside["status"]
                else:
                    reason = "Prediction tolerance exceeded"
                    kinds = list(TOLERANCES) if group == "joint" else [group]
                    kind = max(kinds, key=lambda k: outside[k] / TOLERANCES[k])
                results.append(dict(
                    parameter=last["parameter"], readout=group, tolerance_factor=factor, side=side,
                    inside_value=last["value"], inside_coordinate=last["coordinate"],
                    outside_value=outside["value"] if outside else "",
                    outside_coordinate=outside["coordinate"] if outside else "",
                    normalized_gap=abs(outside["coordinate"] - last["coordinate"]) if outside else "",
                    reason=reason, limiting_readout=kind, sample=outside[kind + "_sample"] if kind else "",
                ))
    return results


def scan(source, bootstrap, output, limit, prior):
    output.mkdir(exist_ok=False, parents=True)
    model = open_culture(source)
    base = load_vector(model, source / "F16_w1/baseline/best.tsv")
    forward = Forward(model, limit - prior)
    reference, checks, flow_hash = verified_baseline(forward, source, bootstrap, base)
    labels, manifest = sample_manifest(model)
    write(output / "sample_index.tsv", manifest)
    write(output / "validation.tsv", checks)
    if not all(row["passed"] for row in checks):
        raise RuntimeError("V7 baseline validation failed")
    names = model.par.names[:14]
    points = {name: {} for name in names}
    matched = []
    for name in MATCHED:
        folder = bootstrap / "anchors" / name
        design = read(folder / "design.tsv")[0]
        matched.append((folder, design["parameter"], float(design["coordinate"])))

    with gzip.open(output / "sample_changes.tsv.gz", "wt", newline="") as stream:
        fieldnames = ("parameter", "coordinate", "value", "readout", "sample", "baseline", "prediction", "change")
        writer = csv.DictWriter(stream, fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()

        def evaluate(name, coordinate):
            if coordinate in points[name]:
                return points[name][coordinate]
            i = model.par.indices[name]
            x, value = fixed_vector(model, base, i, coordinate)
            if coordinate == base[i]:
                status, margin, obs = "Verified", "", reference
            else:
                status, margin, details = forward.evaluate(x)
                try:
                    obs = observations(model, details) if details is not None else None
                except ArithmeticError:
                    status, obs = "Numerical failure", None
            point = dict(parameter=name, coordinate=coordinate, value=value, status=status, donor_margin=margin)
            point.update(dict.fromkeys(measure_fields(), ""))
            if obs is not None:
                delta = changes(reference, obs)
                point.update(peak_fields(delta, labels))
                for kind, values in delta.items():
                    scalar = reference[kind].ndim == 1
                    for i, diff in enumerate(values):
                        writer.writerow(dict(parameter=name, coordinate=coordinate, value=value,
                            readout=kind, sample=labels[kind][i], change=float(diff),
                            baseline=float(reference[kind][i]) if scalar else "",
                            prediction=float(obs[kind][i]) if scalar else ""))
            points[name][coordinate] = point
            return point

        for name in PILOT:
            c = float(base[model.par.indices[name]])
            zero = evaluate(name, 0.0)
            center = evaluate(name, c)
            moved = False
            for step in (0.01, -0.01, 0.002, -0.002):
                if 0 <= c + step <= 1:
                    nearby = evaluate(name, c + step)
                    print(f'{name} pilot at normalized step {step:+g}: {nearby["status"]}', flush=True)
                    if nearby["status"] == "Verified" and max(nearby[k] for k in TOLERANCES) > 0:
                        moved = True
                        break
            passed = (zero["value"] == 0 and zero["status"] != "Numerical failure" and moved
                      and all(center[k] == 0 for k in TOLERANCES))
            checks.append(dict(check=f"{name} exact-zero and frozen-coordinate pilot",
                               error=int(not passed), tolerance=0, passed=passed))
        write(output / "validation.tsv", checks)
        if not all(row["passed"] for row in checks):
            raise RuntimeError("The two-mechanism pilot failed")
        print("Passed baseline and both exact-zero pilots; releasing all 14 mechanisms", flush=True)

        comparisons = []
        for folder, name, coordinate in matched:
            fixed = evaluate(name, coordinate)
            fitted = load_vector(model, folder / "generator.tsv")
            if abs(fitted[model.par.indices[name]] - coordinate) > 2e-12:
                raise ValueError(f"The archived fit does not match the fixed coordinate: {folder.name}")
            status, _, details = forward.evaluate(fitted)
            if status != "Verified":
                raise ArithmeticError("The archived refitted vector did not replay")
            archived = peak_fields(changes(reference, observations(model, details)), labels)
            for mode, row in (("Other parameters fixed", fixed), ("Other parameters refitted", archived)):
                comparisons.append(dict(anchor=folder.name, parameter=name, value=fixed["value"], mode=mode,
                                        status=fixed["status"] if row is fixed else status,
                                        **{field: row[field] for field in measure_fields()}))
        write(output / "matched_comparison.tsv", comparisons)

        limited = False
        try:
            for name, bank in points.items():
                center = float(base[model.par.indices[name]])
                coordinates = set(np.linspace(0, 1, 21)) | {center}
                coordinates.update(center + dx for dx in (-0.02, -0.01, 0.01, 0.02) if 0 <= center + dx <= 1)
                for coordinate in sorted(coordinates):
                    evaluate(name, float(coordinate))
                print(f"Coarse scan complete for {name}", flush=True)
            for name, bank in points.items():
                while candidates := list(crossings(bank)):
                    for coordinate in candidates:
                        evaluate(name, coordinate)
        except EvaluationLimit:
            limited = True

    rows = [bank[k] for bank in points.values() for k in sorted(bank)]
    ranges = [row for name, bank in points.items() if float(base[model.par.indices[name]]) in bank
              for row in summarize_ranges(bank, float(base[model.par.indices[name]]))]
    write(output / "point_summary.tsv", rows)
    write(output / "ranges.tsv", ranges)
    write(output / "run_receipt.tsv", [dict(
        status="Evaluation limit reached" if limited else "Complete",
        parameters=len([bank for bank in points.values() if bank]), evaluated_points=len(rows),
        forward_evaluations=sum(forward.calls.values()), prediction_evaluations=forward.calls["prediction"],
        supply_evaluations=forward.calls["supply"], prior_evaluation_upper_bound=prior,
        total_evaluations_upper_bound=prior + sum(forward.calls.values()),
        evaluation_limit=limit, resolution=RESOLUTION,
        baseline_sha256=digest(source / "F16_w1/baseline/best.tsv"), measured_flow_sha256=flow_hash,
        max_count_change=TOLERANCES["count"], max_death_change=TOLERANCES["death"],
        max_karyotype_tv=TOLERANCES["karyotype"], max_flow_tv=TOLERANCES["flow"],
    )])
    print(f"Recorded {len(rows)} sweep points and {sum(forward.calls.values())} forward evaluations", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "bootstrap", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--max-evaluations", type=int, default=2000)
    parser.add_argument("--prior-evaluations", type=int, default=0)
    args = parser.parse_args()
    if not 0 <= args.prior_evaluations or not 100 <= args.max_evaluations - args.prior_evaluations or args.max_evaluations > 2000:
        parser.error("At least 100 evaluations must remain within the 2,000-evaluation ceiling")
    scan(args.source.resolve(), args.bootstrap.resolve(), args.output.resolve(), args.max_evaluations,
         args.prior_evaluations)

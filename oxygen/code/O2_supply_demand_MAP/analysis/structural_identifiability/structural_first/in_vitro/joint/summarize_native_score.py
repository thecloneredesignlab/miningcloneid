"""Audit collected scores and summarize the two native sensitivity scans."""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import math
from itertools import pairwise
from pathlib import Path

from native_score_plan import ARMS, LOCAL, PARTS, evaluated, registry
from records import read, write


CAPS = {
    "production": dict(preflight=20, scan=350, refine=235, replay=70),
    "v7": dict(preflight=20, scan=700, refine=465, replay=140),
}
SIZES = {
    "production": dict(growth=114, karyotype=12, flow=20, mean_ploidy=12),
    "v7": dict(count=225, death=195, karyotype=6, flow=16, mean_ploidy=6),
}


def coordinate(x, spec):
    lo, hi = spec["lower"], spec["upper"]
    if spec["transform"] == "log":
        return math.log(x / lo) / math.log(hi / lo)
    if spec["transform"] == "log1p":
        scale = spec["scale"]
        a, b, value = (math.log1p(v / scale) for v in (lo, hi, x))
        return (value - a) / (b - a)
    return (x - lo) / (hi - lo)


def predictions(path):
    with gzip.open(path, "rt") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def prediction_audit(arm, directory, replay_targets, expected):
    values = defaultdict(dict)
    groups = defaultdict(list)
    for row in predictions(directory / "predictions.tsv.gz"):
        point = row["point_id"]
        readout = row["readout"]
        key = (readout, row["sample"], row["bin"])
        pred, ref, shift = (float(row[k]) for k in ("prediction", "reference", "delta"))
        assert all(math.isfinite(x) for x in (pred, ref, shift))
        assert math.isclose(pred - ref, shift, rel_tol=1e-8, abs_tol=1e-8)
        if point in replay_targets:
            if key in values[point]:
                raise ValueError(f"Duplicate prediction key at {point}")
            values[point][key] = pred
        groups[point, readout, row["sample"]].append((row["bin"], pred, ref, shift))

    assert {q[0] for q in groups} == expected
    counts = defaultdict(Counter)
    maxima = defaultdict(dict)
    for (point, readout, sample), numbers in groups.items():
        counts[point][readout] += 1
        if readout in ("karyotype", "flow"):
            factor = 1
            if readout == "flow" and arm == "production":
                bins = [float(x[0]) for x in numbers]
                factor = (max(bins) - min(bins)) / (len(bins) - 1)
            for i in (1, 2):
                assert math.isclose(sum(x[i] for x in numbers) * factor, 1, abs_tol=1e-8)
            shift = sum(abs(x[3]) for x in numbers) * 0.5 * factor
        else:
            assert len(numbers) == 1
            _, _, ref, delta = numbers[0]
            scale = (100 / ref if readout == "count" else 100 if readout == "death" else 1)
            shift = abs(delta * scale)
        if shift > maxima[point].get(readout, (-1, ""))[0]:
            maxima[point][readout] = (shift, sample)
    assert all(c == SIZES[arm] for c in counts.values())
    return values, maxima


def audit_arm(root, arm, ledger):
    store = root / arm
    receipts = {phase: read(store / phase / "receipt.tsv")[0] for phase in CAPS[arm]
                if (store / phase / "receipt.tsv").is_file()}
    assert {"preflight", "scan", "replay"} <= set(receipts)
    replay = {row["point_id"]: row for row in read(store / "replay/scores.tsv")}
    captured = {}
    originals = {}
    maxima = {}
    original_days = defaultdict(list)
    replay_days = defaultdict(list)
    for phase, receipt in receipts.items():
        directory = store / phase
        calls = read(directory / "call_ledger.tsv")
        assert receipt["status"] == "Complete" and int(receipt["calls"]) == len(calls)
        assert len(calls) <= CAPS[arm][phase]
        counts = Counter(r["kind"] for r in calls)
        ledger.append(dict(environment=arm, phase=phase, points=receipt["points"],
                           production_score_calls=counts["production_score"],
                           v7_supply_calls=counts["v7_supply"], v7_score_calls=counts["v7_score"],
                           calls=len(calls), cap=CAPS[arm][phase]))
        rows = read(directory / "scores.tsv")
        assert len(rows) == int(receipt["points"])
        if phase != "preflight":
            grid = read(root / "plans" / f"{arm}_{phase}.tsv")
            assert [(r["point_id"], r["parameter"], float(r["value"])) for r in grid] == [
                (r["point_id"], r["parameter"], float(r["value"])) for r in rows
            ]
        tested = {r["point_id"] for r in rows if r["status"] == "Verified"}
        if arm == "production":
            days = read(directory / "passage_days.tsv")
            assert Counter(r["point_id"] for r in days) == {point: 122 for point in tested}
            if phase != "preflight":
                capture = replay_days if phase == "replay" else original_days
                for row in days:
                    if row["point_id"] in replay:
                        capture[row["point_id"]].append(tuple(row[k] for k in (
                            "segment", "observation_day", "propagation_day", "donor_status"
                        )))
        by_point, maxima[phase] = prediction_audit(arm, directory, replay, tested)
        if phase in ("scan", "refine"):
            originals.update({r["point_id"]: r for r in rows})
            captured.update(by_point)
        elif phase == "replay":
            replay_predictions = by_point
    validation = []
    for key, fresh in replay.items():
        old = originals[key]
        assert (old["parameter"], old["status"], float(old["value"])) == (
            fresh["parameter"], fresh["status"], float(fresh["value"]))
        assert old["limiting_constraint"] == fresh["limiting_constraint"]
        if arm == "production":
            assert original_days[key] == replay_days[key]
            for day in ("changed_observation_days", "changed_propagation_days"):
                assert old[day] == fresh[day]
        fields = ("total", *PARTS[arm], "donor_margin")
        discrepancy = max((abs(float(fresh[k]) - float(old[k])) for k in fields
                           if fresh[k] and old[k]), default=0)
        assert discrepancy <= (1e-8 if arm == "production" else 1e-6)
        max_prediction_error = 0.0
        if fresh["status"] == "Verified":
            a, b = captured[key], replay_predictions[key]
            assert a.keys() == b.keys()
            assert all(math.isclose(a[label], b[label], rel_tol=1e-8, abs_tol=1e-8) for label in a)
            max_prediction_error = max(abs(a[label] - b[label]) for label in a)
        validation.append(dict(environment=arm, point_id=key, parameter=fresh["parameter"],
                               status=fresh["status"], max_score_error=discrepancy,
                               max_prediction_error=max_prediction_error, passed=True))
    return validation, {point: r for phase in ("scan", "refine")
                         for point, r in maxima.get(phase, {}).items()}


def summarize(root):
    ledger, replays, curves, matched, common, transitions = [], [], [], [], [], []
    summaries = defaultdict(dict)
    for arm in ARMS:
        validated, predictions_max = audit_arm(root, arm, ledger)
        replays.extend(validated)
        base, = read(root / arm / "preflight/reference_score.tsv")
        specs = registry(root, arm)
        grid = {r["point_id"]: r["purpose"] for phase in ("scan", "refine")
                if (root / "plans" / f"{arm}_{phase}.tsv").is_file()
                for r in read(root / "plans" / f"{arm}_{phase}.tsv")}
        phases = evaluated(root, arm, ("scan", "refine"))
        signatures = defaultdict(list)
        if arm == "production":
            for phase in ("scan", "refine"):
                table = root / arm / phase / "passage_days.tsv"
                if table.is_file():
                    for r in read(table):
                        signatures[r["point_id"]].append((r["segment"], r["observation_day"], r["propagation_day"]))
            for r in read(root / arm / "preflight/passage_days.tsv"):
                if r["point_id"] == "Base1":
                    signatures["Base"].append((r["segment"], r["observation_day"], r["propagation_day"]))

        for name, spec in specs.items():
            tested = phases[name]
            assert tested and any(r["status"] == "Verified" for r in tested)
            baseline = dict(base, point_id="Base", value=spec["center"], status="Verified",
                            changed_observation_days=0, changed_propagation_days=0)
            ordered = sorted([*tested, baseline], key=lambda r: r["value"])
            entries = []
            if arm == "production":
                for low, high in pairwise(ordered):
                    if low["status"] != "Verified" or high["status"] != "Verified":
                        continue
                    a, b = (signatures[r["point_id"]] for r in (low, high))
                    assert len(a) == len(b) == 122
                    for section, i in (("Observation", 1), ("Propagation", 2)):
                        changed = [(u[0], u[i], w[i]) for u, w in zip(a, b) if u[i] != w[i]]
                        for segment, day_low, day_high in changed:
                            transitions.append(dict(
                                parameter=name, kind=section, segment=segment, lower_point=low["point_id"],
                                upper_point=high["point_id"], lower_value=low["value"], upper_value=high["value"],
                                lower_day=day_low, upper_day=day_high,
                                score_difference=float(high["total"]) - float(low["total"])
                            ))
            block = 0
            previous = ""
            for r in ordered:
                current = r["point_id"]
                if arm == "production" and signatures[previous] != signatures[current]:
                    block += 1
                previous = current
                entry = dict(environment=arm, parameter=name, point_id=current, value=r["value"],
                             perturbation_pct=100 * (r["value"] / spec["center"] - 1),
                             native_coordinate=coordinate(r["value"], spec), status=r["status"],
                             purpose=grid.get(current, "Archived reference"), day_block=block,
                             changed_observation_days=r["changed_observation_days"],
                             changed_propagation_days=r["changed_propagation_days"])
                for k in ("total", "growth", "count", "death", "karyotype", "flow"):
                    entry["delta_" + k] = float(r[k]) - float(base[k]) if r.get(k) else ""
                parts = PARTS[arm]
                if r["status"] == "Verified":
                    assert abs(sum(entry["delta_" + k] for k in parts) - entry["delta_total"]) < 1e-6
                    driver = max(parts, key=lambda k: abs(entry["delta_" + k]))
                else:
                    driver = ""
                entry["largest_absolute_component"] = driver
                for k in ("growth", "count", "death", "karyotype", "flow", "mean_ploidy"):
                    maximum, sample = predictions_max.get(current, {}).get(k, ("", ""))
                    entry[k + "_max_change"] = maximum
                    entry[k + "_max_sample"] = sample
                entries.append(entry)
            curves.extend(entries)
            by_purpose = {r["purpose"]: r for r in entries}
            steps = {}
            for side in (-1, 1):
                for step in LOCAL:
                    requested = side * step * 100
                    hit = by_purpose.get(f"Matched {requested:+g}% step")
                    valid_domain = spec["lower"] <= spec["center"] * (1 + side * step) <= spec["upper"]
                    status = hit["status"] if hit else "No distinct sampled value" if valid_domain else "Outside domain"
                    result = dict(environment=arm, parameter=name, step_pct=requested, status=status,
                                  delta_total=hit["delta_total"] if hit else "",
                                  largest_absolute_component=hit["largest_absolute_component"] if hit else "")
                    matched.append(result)
                    steps[requested] = result
            statuses = Counter(r["status"] for r in tested)
            verified = [e for e in entries if e["point_id"] != "Base" and e["status"] == "Verified"]
            data = dict(reference=spec["center"], points=len(tested), verified=statuses["Verified"],
                        supply_failures=statuses["Infeasible donor supply"], other_failures=sum(
                            amount for status, amount in statuses.items()
                            if status not in ("Verified", "Infeasible donor supply")
                        ),
                        minimum_score_change=min(e["delta_total"] for e in verified),
                        maximum_score_change=max(e["delta_total"] for e in verified),
                        feasible_lower=min(e["value"] for e in [*verified, baseline]),
                        feasible_upper=max(e["value"] for e in [*verified, baseline]),
                        max_observation_days_changed=max((int(e["changed_observation_days"] or 0)
                                                          for e in verified), default=0) if arm == "production" else "",
                        max_propagation_days_changed=max((int(e["changed_propagation_days"] or 0)
                                                          for e in verified), default=0) if arm == "production" else "")
            for step, label in ((-5.0, "down_5pct"), (5.0, "up_5pct")):
                for key in ("status", "delta_total", "largest_absolute_component"):
                    data[label + "_" + key] = steps[step][key]
            summaries[name][arm] = data
    common_lookup = defaultdict(list)
    for r in curves:
        common_lookup[r["parameter"], r["environment"]].append(r)
    for name in summaries:
        for prod in common_lookup[name, "production"]:
            matches = [v7 for v7 in common_lookup[name, "v7"]
                       if math.isclose(prod["value"], v7["value"], rel_tol=4e-14, abs_tol=0)]
            if matches:
                v7 = min(matches, key=lambda r: abs(prod["value"] - r["value"]))
                common.append(dict(parameter=name, **{
                    r["environment"] + "_" + key: r[key] for r in (prod, v7)
                    for key in ("value", "status", "delta_total", "largest_absolute_component")
                }))
    comparison = [dict(parameter=name, **{arm + "_" + key: value for arm in ARMS
                                         for key, value in entries[arm].items()})
                  for name, entries in summaries.items()]
    assert len(comparison) == 14 and sum(row["calls"] for row in ledger) <= 2000
    write(root / "call_accounting.tsv", ledger)
    write(root / "replay_verification.tsv", replays)
    write(root / "score_and_prediction_changes.tsv", curves)
    write(root / "parameter_comparison.tsv", comparison)
    write(root / "matched_steps.tsv", matched)
    write(root / "matched_natural_values.tsv", common)
    write(root / "production_day_transitions.tsv", transitions)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    summarize(parser.parse_args().root)

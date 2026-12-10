"""Refine and independently audit the archived seed144 tolerance brackets."""

import argparse
import math
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

from native_prediction_ranges import GROWTH, TV, SUPPLY, tolerance_labels
from native_score_plan import interpolate, registry
from records import digest, read, write
from summarize_native_score import coordinate, prediction_audit, predictions


LIMITS = {"growth": GROWTH, "karyotype": TV, "flow": TV}
NORMAL = 0.001
FINE = 0.0005
MAIN, EXTRA, TECHNICAL = 90, 54, 10
PREFLIGHT, REPLAY = 4, 42


def day_records(folder):
    rows = defaultdict(list)
    for row in read(folder / "passage_days.tsv"):
        rows[row["point_id"]].append(tuple(row[key] for key in (
            "segment", "observation_day", "propagation_day", "donor_status")))
    assert all(len(group) == 122 for group in rows.values())
    return rows


def peaks(folder):
    values = defaultdict(dict)
    path = folder / "prediction_peaks.tsv"
    if path.exists():
        for row in read(path):
            values[row["point_id"]][row["readout"]] = (float(row["change"]), row["sample"])
    return values


def selected_predictions(folder, wanted):
    captured = defaultdict(dict)
    for row in predictions(folder / "predictions.tsv.gz"):
        if row["point_id"] in wanted:
            key = tuple(row[k] for k in ("readout", "sample", "bin"))
            entries = captured[row["point_id"]]
            assert key not in entries
            entries[key] = (float(row["prediction"]), float(row["reference"]))
    return captured


def receipt(folder, phase, count):
    summary, = read(folder / "receipt.tsv")
    assert summary["status"] == "Complete" and summary["phase"] == phase
    ledger = read(folder / "call_ledger.tsv")
    rows = read(folder / "scores.tsv")
    assert count == int(summary["calls"]) == len(ledger) == len(rows)
    assert [r["point_id"] for r in rows] == [r["point_id"] for r in ledger]
    assert len({r["point_id"] for r in rows}) == count
    return rows


def match_reference(study, folder, sources, plan, phase):
    rows = receipt(folder, phase, len(plan))
    assert [r["point_id"] for r in rows] == [r["point_id"] for r in plan]
    tested = {row["point_id"] for row in rows if row["status"] == "Verified"}
    _, audited = prediction_audit("production", folder, set(), tested)
    exported = peaks(folder)
    assert set(exported) == tested
    for sample, kinds in exported.items():
        for readout, (change, _) in kinds.items():
            assert math.isclose(change, audited[sample][readout][0], rel_tol=0, abs_tol=1e-12)

    new_pred = selected_predictions(folder, tested)
    new_days = day_records(folder)
    reference_ids = {r["point_id"]: r.get("reference_point_id", r["point_id"]) for r in plan}
    validations = {}
    for source in sources:
        old_scores = {r["point_id"]: r for r in read(source / "scores.tsv")}
        selected = set(old_scores) & set(reference_ids.values())
        if not selected:
            continue
        old_days = day_records(source)
        old_pred = selected_predictions(source, {reference_ids[key] for key in tested} & selected)
        old_fail = source / "donor_failures.tsv"
        old_failures = {r["point_id"]: r for r in read(old_fail)} if old_fail.exists() else {}
        new_fail = folder / "donor_failures.tsv"
        new_failures = {r["point_id"]: r for r in read(new_fail)} if new_fail.exists() else {}
        for row in rows:
            key = row["point_id"]
            source_id = reference_ids[key]
            if source_id not in selected:
                continue
            assert key not in validations
            old = old_scores[source_id]
            for field in ("parameter", "status", "limiting_constraint",
                          "changed_observation_days", "changed_propagation_days"):
                assert row[field] == old[field], (key, field, row[field], old[field])
            assert row["status"] in ("Verified", SUPPLY)
            if row["value"]:
                assert math.isclose(float(row["value"]), float(old["value"]), rel_tol=1e-14)
                assert math.isclose(float(row["value"]),
                                    float(next(p["value"] for p in plan if p["point_id"] == key)), rel_tol=1e-14)
            fit_fields = ("total", "growth", "karyotype", "flow", "donor_margin")
            assert all(bool(row[k]) == bool(old[k]) for k in fit_fields)
            score_error = max((abs(float(row[k]) - float(old[k]))
                               for k in fit_fields if row[k]), default=0)
            assert score_error <= 1e-8
            prediction_error = 0.0
            if key in tested:
                assert new_days[key] == old_days[source_id] and new_pred[key].keys() == old_pred[source_id].keys()
                for label, pair in new_pred[key].items():
                    for new, reference in zip(pair, old_pred[source_id][label], strict=True):
                        assert math.isclose(new, reference, rel_tol=1e-8, abs_tol=1e-8)
                        prediction_error = max(prediction_error, abs(new - reference))
                for readout, threshold in LIMITS.items():
                    assert ((exported[key][readout][0] > threshold) ==
                            (audited[key][readout][0] > threshold))
            else:
                for field in ("failed_child", "parent_segment"):
                    assert new_failures[key][field] == old_failures[source_id][field]
                for field in ("required_cells", "available_cells", "supply_ratio"):
                    assert math.isclose(float(new_failures[key][field]), float(old_failures[source_id][field]),
                                        rel_tol=1e-8, abs_tol=1e-8)
            validations[key] = dict(point_id=key, reference_point_id=source_id, status=row["status"], passed=True,
                                    maximum_score_error=score_error, maximum_prediction_error=prediction_error,
                                    days_or_supply_reproduced=True)
    assert set(validations) == {r["point_id"] for r in plan}
    write(study / f"{phase}_audit.tsv", validations.values())


def preflight(study, native):
    folder = study / "production/endpoint_preflight"
    saved = native / "production/preflight"
    for name in ("parameter_registry.tsv", "samples.tsv", "reference_score.tsv"):
        assert read(folder / name) == read(saved / name), name
    # An older exporter coerced the logical flag to zero and string modes to blanks.
    full_vector = read(folder / "reference_vector.tsv")
    legacy_modes = {"harvest_init_multiplier": ("FALSE", "0"),
                    "ploidy_O2_death": ("ploidy_related", ""), "start_with": ("chr_number", "")}
    for row in full_vector:
        if row["parameter"] in legacy_modes:
            actual, legacy = legacy_modes[row["parameter"]]
            assert row["value"] == actual
            row["value"] = legacy
    assert full_vector == read(saved / "reference_vector.tsv")
    original_plan = read(study / "plans/production_endpoint_preflight.tsv")
    archived = read(study / "plans/refinement_candidates.tsv")
    plan = []
    for row in original_plan:
        key = row["point_id"]
        if row["parameter"]:
            match, = (r for r in archived if r["parameter"] == row["parameter"] and
                      float(r["outside"]) == float(row["value"]))
            key = match["outside_point"]
        plan.append(dict(row, reference_point_id=key))
    assert len(plan) == PREFLIGHT
    write(study / "preflight_reference_map.tsv", plan)
    match_reference(study, folder, [saved, native / "production/scan"], plan, "endpoint_preflight")
    write(study / "preflight_gate.tsv", [dict(status="Passed", independent_replays=PREFLIGHT,
                                            production_objective=read(folder / "reference_score.tsv")[0]["total"],
                                            audit_sha256=digest(study / "endpoint_preflight_audit.tsv"))])


def archived_points(study, native):
    summary = read(study / "plans/score_and_prediction_changes.tsv")
    days = {}
    for phase in ("scan", "refine"):
        days.update(day_records(native / "production" / phase))
    points = {}
    for row in summary:
        key = row["point_id"]
        if row["environment"] != "production" or key == "Base":
            continue
        point = dict(point_id=key, value=float(row["value"]), coord=float(row["native_coordinate"]),
                     status=row["status"], parameter=row["parameter"], days=days.get(key))
        if point["status"] == "Verified":
            assert point["days"]
            for readout in LIMITS:
                point[readout] = float(row[f"{readout}_max_change"])
                point[readout + "_sample"] = row[f"{readout}_max_sample"]
        points[key] = point
    assert len(points) == 368
    return points


def good(point):
    return point["status"] == "Verified" and not tolerance_labels(point, LIMITS)


def switched(inside, outside):
    if outside["status"] != "Verified":
        return [], []
    result = [[], []]
    for a, b in zip(inside["days"], outside["days"], strict=True):
        assert a[0] == b[0]
        for key, offset in enumerate((1, 2)):
            if a[offset] != b[offset]:
                result[key].append(a[0])
    return result


def width(bracket):
    return abs(bracket["inside"]["coord"] - bracket["outside"]["coord"])


def order(row, archive):
    a, b = (archive[row[k]] for k in ("inside_point", "outside_point"))
    if any(switched(a, b)):
        return 0
    if len(tolerance_labels(b, LIMITS)) > 1:
        return 1
    return 2


def live_point(folder, key, spec):
    matches = [row for row in read(folder / "scores.tsv") if row["point_id"] == key]
    row, = matches
    value = float(row["value"])
    row.update(value=value, coord=coordinate(value, spec), days=None)
    if row["status"] == "Verified":
        row["days"] = day_records(folder)[key]
        for readout, (change, sample) in peaks(folder)[key].items():
            row[readout], row[readout + "_sample"] = change, sample
    return row


def try_point(child, folder, pathway, name, value, spec, allocation):
    key = f"N{sum(allocation.values()) + 1:04d}"
    allocation[pathway] += 1
    child.stdin.write(f"{key}\t{name}\t{value:.17g}\n")
    child.stdin.flush()
    for line in child.stdout:
        if line.rstrip("\r\n") == f"NATIVE_POINT_DONE\t{key}":
            return live_point(folder, key, spec)
        print(line, end="", flush=True)
    raise RuntimeError(f"Production runner returned without an acknowledgement for {key}")


def advance(bracket, child, folder, specs, allocation, pathway, target):
    row = bracket["record"]
    name = row["parameter"]
    spec = specs[name]
    cap = MAIN if pathway == "Main" else EXTRA
    while width(bracket) > target + 1e-12 and allocation[pathway] < cap:
        inside, outside = bracket["inside"], bracket["outside"]
        value = interpolate(inside["value"], outside["value"], 0.5, spec)
        point = try_point(child, folder, pathway, name, value, spec, allocation)
        if point["status"] == "Numerical failure" and allocation["Technical"] < TECHNICAL:
            point = try_point(child, folder, "Technical", name, value, spec, allocation)
        if point["status"] not in ("Verified", SUPPLY):
            bracket["blocked"] = point["status"]
            return
        bracket["inside" if good(point) else "outside"] = point
        if pathway == "Reserve" and width(bracket) <= NORMAL + 1e-12 and not needs_extra(bracket):
            return


def needs_extra(bracket):
    a, b = bracket["inside"], bracket["outside"]
    return (width(bracket) > NORMAL + 1e-12 or any(switched(a, b)) or
            b["status"] == SUPPLY or len(tolerance_labels(b, LIMITS)) > 1)


def solve(study, native, archive, v7_root):
    gate, = read(study / "preflight_gate.tsv")
    assert gate["status"] == "Passed"
    assert gate["audit_sha256"] == digest(study / "endpoint_preflight_audit.tsv")
    specs = registry(native, "production")
    saved = archived_points(study, native)
    candidates = read(study / "plans/refinement_candidates.tsv")
    assert len(candidates) == 21
    candidates.sort(key=lambda row: order(row, saved))
    assert Counter(order(row, saved) for row in candidates) == {0: 7, 1: 11, 2: 3}
    brackets = []
    for row in candidates:
        a, b = (saved[row[k]] for k in ("inside_point", "outside_point"))
        assert good(a) and not good(b)
        assert a["parameter"] == b["parameter"] == row["parameter"]
        assert a["value"] == float(row["inside"]) and b["value"] == float(row["outside"])
        brackets.append(dict(record=row, inside=a, outside=b, blocked=""))
    output = study / "production/endpoint_solver"
    assert not output.exists()
    cmd = ["bash", str(study / "code/run_native_score_red.sh"), "production", "endpoint_solver",
           str(study), str(archive), str(v7_root)]
    allocation = dict(Main=0, Reserve=0, Technical=0)
    with subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1) as child:
        for bracket in brackets:
            advance(bracket, child, output, specs, allocation, "Main", NORMAL)
        for bracket in brackets:
            if not bracket["blocked"] and needs_extra(bracket):
                advance(bracket, child, output, specs, allocation, "Reserve", FINE)
        child.stdin.close()
        for line in child.stdout:
            print(line, end="", flush=True)
        assert child.wait() == 0
    receipt(output, "endpoint_solver", sum(allocation.values()))
    assert PREFLIGHT + sum(allocation.values()) + REPLAY <= 200
    plans, results = [], []
    for bracket in brackets:
        original, a, b = (bracket[key] for key in ("record", "inside", "outside"))
        name, side = original["parameter"], original["side"]
        turns = switched(a, b)
        labels = tolerance_labels(b, LIMITS)
        for point in (a, b):
            plans.append(dict(point_id=point["point_id"], parameter=name, value=point["value"]))
        results.append(dict(parameter=name, side=side, archived_inside=original["inside"],
                            archived_outside=original["outside"], inside=a["value"], outside=b["value"],
                            inside_point=a["point_id"], outside_point=b["point_id"],
                            normalized_width=width(bracket), first_failing_status=b["status"],
                            first_failing_readouts=",".join(labels),
                            precedence=("Prediction/supply unresolved" if b["status"] == SUPPLY else
                                        "Readout order unresolved" if len(labels) > 1 else
                                        "Single readout at first failing probe"),
                            observation_day_switches=",".join(turns[0]), propagation_day_switches=",".join(turns[1]),
                            technical_block=bracket["blocked"]))
    assert len(plans) == len({r["point_id"] for r in plans}) == REPLAY
    write(study / "plans/production_endpoint_replay.tsv", plans)
    write(study / "solver_endpoints.tsv", results)
    write(study / "solver_allocation.tsv", [allocation])


def replay(study, native):
    plan = read(study / "plans/production_endpoint_replay.tsv")
    assert len(plan) == REPLAY
    match_reference(study, study / "production/endpoint_replay",
                    [native / "production/scan", native / "production/refine",
                     study / "production/endpoint_solver"], plan, "endpoint_replay")
    allocations, = read(study / "solver_allocation.tsv")
    totals = [("Production SIF preflight", PREFLIGHT, PREFLIGHT),
              ("Main bracket refinement", int(allocations["Main"]), MAIN),
              ("Targeted reserve", int(allocations["Reserve"]), EXTRA),
              ("Technical reserve", int(allocations["Technical"]), TECHNICAL),
              ("Independent endpoint replay", REPLAY, REPLAY)]
    assert sum(n for _, n, _ in totals) <= 200
    write(study / "forward_accounting.tsv", [dict(stage=stage, calls=n, cap=cap) for stage, n, cap in totals])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("preflight", "solve", "replay"))
    parser.add_argument("study", type=Path)
    parser.add_argument("native", type=Path)
    parser.add_argument("archive", type=Path, nargs="?")
    parser.add_argument("v7_root", type=Path, nargs="?")
    args = parser.parse_args()
    if args.action == "solve":
        assert args.archive and args.v7_root
        solve(args.study, args.native, args.archive, args.v7_root)
    else:
        {"preflight": preflight, "replay": replay}[args.action](args.study, args.native)

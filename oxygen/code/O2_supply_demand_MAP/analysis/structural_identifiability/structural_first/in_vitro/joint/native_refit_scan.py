"""Scan a verified production refit while holding all other mechanisms fixed."""

import argparse
import math
import subprocess
from pathlib import Path

from native_prediction_ranges import SIDES, evaluated_side
from native_prediction_refinement import (
    FINE, LIMITS, NORMAL, day_records, match_reference, peaks, receipt,
    selected_predictions, good, needs_extra, try_point,
)
from native_score_plan import interpolate
from records import digest, read, write
from summarize_native_score import coordinate

CAP = 500
LOCAL = (0.00125, 0.0025, 0.005, 0.01, 0.02, 0.04, 0.08, 0.16, 0.32)


def refit_preflight(study, original):
    folder = study / "production/refit_preflight"
    rows = receipt(folder, "refit_preflight", 2)
    assert [r["point_id"] for r in rows] == ["Base1", "Base2"]
    assert all(r["status"] == "Verified" for r in rows)
    assert {tuple(r[k] for k in ("total", "growth", "karyotype", "flow")) for r in rows} == {
        tuple(rows[0][k] for k in ("total", "growth", "karyotype", "flow"))
    }
    values = selected_predictions(folder, {"Base1", "Base2"})
    days = day_records(folder)
    assert values["Base1"] == values["Base2"] and days["Base1"] == days["Base2"]
    refit_registry = read(folder / "parameter_registry.tsv")
    mechanisms = {r["parameter"] for r in refit_registry}
    for file in ("reference_vector.tsv", "parameter_registry.tsv"):
        old, new = (read(p / file) for p in (original, folder))
        field = "value" if file == "reference_vector.tsv" else "center"
        for r in old:
            if r["parameter"] in mechanisms:
                r.pop(field)
        for r in new:
            if r["parameter"] in mechanisms:
                r.pop(field)
        assert new == old, file
    refit_q = float(rows[0]["total"])
    original_q = float(read(original / "reference_score.tsv")[0]["total"])
    assert refit_q <= original_q + 1e-8
    write(study / "refit_gate.tsv", [dict(
        status="Passed", replays=2, original_q=original_q, refit_q=refit_q,
        reference_sha256=digest(study / "plans/refit_reference.rds")
    )])


def outward_points(spec, direction, bound):
    center = spec["center"]
    edge = spec[bound]
    candidates = [center * (1 + direction * delta) for delta in LOCAL]
    candidates.extend(interpolate(center, edge, fraction, spec) for fraction in
                      (0.0625, 0.125, 0.25, 0.5, 0.75, 1))
    points = []
    for value in sorted(set(candidates), key=lambda value: direction * value):
        if not 0 < direction * (value - center) <= direction * (edge - center):
            continue
        if not points or not math.isclose(value, points[-1], rel_tol=1e-13, abs_tol=0):
            points.append(value)
        elif value == edge:
            points[-1] = edge
    assert points[-1] == edge
    return points


def scan(study, archive, v7_root):
    gate, = read(study / "refit_gate.tsv")
    assert gate["status"] == "Passed"
    assert gate["reference_sha256"] == digest(study / "plans/refit_reference.rds")
    folder = study / "production/refit_preflight"
    specs = {r["parameter"]: dict(lower=float(r["lower"]), upper=float(r["upper"]), center=float(r["center"]),
                                 transform=r["transform"]) for r in read(folder / "parameter_registry.tsv")}
    out = study / "production/refit_scan"
    cmd = ["bash", str(study / "code/run_native_score_red.sh"), "production", "refit_scan", str(study),
           str(archive), str(v7_root)]
    allocation = dict(Grid=0, Bracket=0, Technical=0)
    sampled, replay_plan = {}, {}
    # Keep a separate base point for each parameter, with the same archived prediction signature.
    base_days = day_records(folder)["Base1"]
    with subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1) as child:
        def probe(name, value, phase):
            if sum(allocation.values()) >= CAP:
                raise RuntimeError("Native refit sensitivity reached the forward allocation")
            point = try_point(child, out, phase, name, value, specs[name], allocation)
            if point["status"] == "Numerical failure" and allocation["Technical"] < 10:
                point = try_point(child, out, "Technical", name, value, specs[name], allocation)
            if point["status"] not in ("Verified", "Infeasible donor supply"):
                raise RuntimeError(f"Unverified point in {name}: {point['status']}")
            return point

        for name, spec in specs.items():
            center = spec["center"]
            base = dict(point_id="Base", value=center, coord=coordinate(center, spec), status="Verified",
                        days=base_days, **dict.fromkeys(LIMITS, 0.0))
            sampled[name] = [base]
            for side, direction, bound in SIDES:
                if math.isclose(center, spec[bound], rel_tol=1e-12, abs_tol=0):
                    continue
                inside, outside = base, None
                for value in outward_points(spec, direction, bound):
                    point = probe(name, value, "Grid")
                    sampled[name].append(point)
                    if not good(point):
                        outside = point
                        break
                    inside = point
                while outside is not None:
                    bracket = dict(inside=inside, outside=outside)
                    target = FINE if needs_extra(bracket) and (
                        outside["status"] != "Verified" or inside["days"] != outside["days"] or
                        sum(outside[k] > t for k, t in LIMITS.items()) > 1
                    ) else NORMAL
                    if abs(inside["coord"] - outside["coord"]) <= target + 1e-12:
                        break
                    value = interpolate(inside["value"], outside["value"], 0.5, spec)
                    point = probe(name, value, "Bracket")
                    sampled[name].append(point)
                    if good(point):
                        inside = point
                    else:
                        outside = point
                for point in (inside, outside):
                    if point is not None and point["point_id"] != "Base":
                        replay_plan[point["point_id"]] = dict(point_id=point["point_id"],
                                                             parameter=name, value=point["value"])
        child.stdin.close()
        for line in child.stdout:
            print(line, end="", flush=True)
        assert child.wait() == 0
    receipt(out, "refit_scan", sum(allocation.values()))
    failures_path = out / "donor_failures.tsv"
    failures = {r["point_id"]: r for r in read(failures_path)} if failures_path.is_file() else {}
    results = []
    for name, spec in specs.items():
        rows = sampled[name]
        days = {r["point_id"]: [p[:3] for p in r["days"]] for r in rows if r["days"] is not None}
        for side, direction, bound in SIDES:
            row = evaluated_side(name, side, direction, bound, spec, rows, days, failures, factor=1.0)
            assert row["limit"] in ("Prediction tolerance exceeded", "Infeasible donor supply",
                                    "Starts at domain boundary", "Domain boundary")
            if row["outside"]:
                assert float(row["bracket_width"]) <= NORMAL + 1e-12
            row["environment"] = "native_refit"
            results.append(row)
    needed = {r[k] for r in results for k in ("inside_point", "outside_point")} - {"", "Base"}
    assert needed == replay_plan.keys() and 0 < len(replay_plan) <= 56
    write(study / "native_refit_directions.tsv", results)
    write(study / "plans/production_refit_replay.tsv", replay_plan.values())
    write(study / "scan_allocation.tsv", [allocation])


def verify_replay(study):
    plan = read(study / "plans/production_refit_replay.tsv")
    source = study / "production/refit_scan"
    match_reference(study, study / "production/refit_replay", [source], plan, "refit_replay")
    # Check the computed tolerance positions against the fresh replay metrics as well.
    replay = peaks(study / "production/refit_replay")
    for r in read(study / "native_refit_directions.tsv"):
        for side in ("inside", "outside"):
            point = r[f"{side}_point"]
            if point in replay:
                labels = ",".join(k for k, t in LIMITS.items() if replay[point][k][0] > t)
                assert labels == (r["readouts"] if side == "outside" else "")
    write(study / "scan_verified.tsv", [dict(status="Passed", directions=28, replayed_points=len(plan),
                                             scan_calls=len(read(source / "call_ledger.tsv")))])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("preflight", "scan", "replay"))
    parser.add_argument("study", type=Path)
    parser.add_argument("source", type=Path, nargs="?")
    parser.add_argument("v7", type=Path, nargs="?")
    args = parser.parse_args()
    if args.action == "preflight":
        refit_preflight(args.study, args.source)
    elif args.action == "scan":
        scan(args.study, args.source, args.v7)
    else:
        verify_replay(args.study)

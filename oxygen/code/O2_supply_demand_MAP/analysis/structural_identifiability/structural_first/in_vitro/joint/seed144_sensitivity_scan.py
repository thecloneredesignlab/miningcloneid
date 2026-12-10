"""Scan the validated production reference using the same V7 prediction tolerances."""

import argparse
from itertools import pairwise
from pathlib import Path

import numpy as np

from prediction_sensitivity import (
    EvaluationLimit, Forward, TOLERANCES, allowed, changes, fixed_vector,
    measure_fields, observations, peak_fields, sample_manifest,
)
from records import digest, read, write
from support_bootstrap import load_vector, open_culture


SIDES = (("Lower", 0.0), ("Upper", 1.0))
RESOLUTION = 0.001
RESERVE_RESOLUTION = 0.0005
SUPPLY = "Infeasible donor supply"
ERROR = "Numerical failure"


def outward(bank, center, bound):
    coordinates = sorted(bank, reverse=bound == 0)
    return [bank[x] for x in coordinates[coordinates.index(center):]]


def first_exit(rows, accepts):
    return next(((last, nxt) for last, nxt in pairwise(rows) if not accepts(nxt)), (rows[-1], None))


def passing(row):
    return allowed(row, "joint", 1.0)


def feasible(row):
    return row["status"] == "Verified"


def gap(last, nxt):
    return abs(nxt["coordinate"] - last["coordinate"])


def bracket(bank, center, bound, accepts, resolution, probe):
    rows = outward(bank, center, bound)
    last, nxt = first_exit(rows, accepts)
    while nxt and nxt["status"] != ERROR and gap(last, nxt) > resolution:
        midpoint = probe(0.5 * (last["coordinate"] + nxt["coordinate"]))
        if accepts(midpoint):
            last = midpoint
        else:
            nxt = midpoint
    return last, nxt


def summarize(parameter, bank, center, bound, side):
    rows = outward(bank, center, bound)
    last, nxt = first_exit(rows, passing)
    supply_ok, supply_fail = first_exit(rows, feasible)
    limiting = [k for k, value in TOLERANCES.items() if nxt and feasible(nxt) and nxt[k] > value]
    readout = max(limiting, key=lambda k: nxt[k] / TOLERANCES[k]) if limiting else ""
    if nxt:
        width = gap(last, nxt)
        reason = "Prediction tolerance exceeded" if limiting else nxt["status"]
        if width > RESOLUTION or nxt["status"] == ERROR:
            reason = "Unresolved bracket"
    else:
        width = ""
        reason = "Domain boundary" if last["coordinate"] == bound else "Scan incomplete"
    return dict(
        parameter=parameter, side=side, center=bank[center]["value"], center_coordinate=center,
        inside=last["value"], inside_coordinate=last["coordinate"],
        outside=nxt["value"] if nxt else "", outside_coordinate=nxt["coordinate"] if nxt else "",
        gap=width, reason=reason, starts_at_bound=center == bound, limiting_readout=readout,
        sample=nxt[readout + "_sample"] if limiting else "",
        readouts_exceeding=",".join(limiting),
        supply_inside=supply_ok["value"] if supply_fail else "",
        supply_outside=supply_fail["value"] if supply_fail else "",
        supply_gap=gap(supply_ok, supply_fail) if supply_fail else "",
        supply_constraint=supply_fail["supply_constraint"] if supply_fail else "",
        supply_outside_margin=supply_fail["donor_margin"] if supply_fail else "",
        sampled_reentry=any(passing(row) for row in rows[rows.index(nxt) + 1:]) if nxt else False,
    )


def evaluator(forward, model, base, reference, labels):
    def run(name, coordinate):
        index = model.par.indices[name]
        x, value = fixed_vector(model, base, index, coordinate)
        status, margin, details = forward.evaluate(x)
        row = dict(parameter=name, coordinate=coordinate, value=value, status=status, donor_margin=margin,
                   supply_constraint=f"S{forward.supply_index + 1:03d}" if forward.supply_index is not None else "")
        row.update(dict.fromkeys(measure_fields(), ""))
        if details is not None:
            row.update(peak_fields(changes(reference, observations(model, details)), labels))
        return row
    return run


def scan(source, preflight, output):
    receipt, = read(preflight / "preflight_receipt.tsv")
    spent = int(receipt["total_evaluations"])
    if receipt["status"] != "Baseline passed" or not 0 < spent <= 40:
        raise ValueError("The original seed144 baseline has no passing budgeted preflight")
    output.mkdir(parents=True, exist_ok=False)
    model = open_culture(source)
    base = load_vector(model, preflight / "seed144_center.tsv")
    labels, manifest = sample_manifest(model)
    if manifest != read(preflight / "sample_index.tsv"):
        raise ValueError("The seed144 sample manifest changed after preflight")
    forward = Forward(model, 1240)
    status, _, details = forward.evaluate(base)
    if status != "Verified":
        raise ValueError("The saved seed144 baseline could not be replayed")
    reference = observations(model, details)
    evaluate = evaluator(forward, model, base, reference, labels)
    names = model.par.names[:14]
    centers = {name: float(base[i]) for i, name in enumerate(names)}
    banks = {name: {} for name in names}
    phases = []

    def probe(name, coordinate):
        bank = banks[name]
        if coordinate not in bank:
            bank[coordinate] = evaluate(name, coordinate)
        return bank[coordinate]

    for name, center in centers.items():
        if not passing(probe(name, center)):
            raise ArithmeticError(f"{name} failed its frozen-center replay")
    for name in ("p_misseg", "buffer_beta"):
        zero = probe(name, 0.0)
        if zero["value"] != 0 or zero["status"] == ERROR:
            raise ArithmeticError(f"{name} failed its exact-zero check")
    directions = [(name, side, bound) for name in names for side, bound in SIDES]
    exhausted = False
    try:
        for name, center in centers.items():
            coordinates = set(np.linspace(0, 1, 21))
            coordinates.update(center + delta for delta in (-0.02, -0.01, 0.01, 0.02)
                               if 0 <= center + delta <= 1)
            for coordinate in sorted(coordinates):
                probe(name, float(coordinate))
        for name, _, bound in directions:
            bracket(banks[name], centers[name], bound, passing, RESOLUTION,
                    lambda z: probe(name, z))
        for name, _, bound in directions:
            bracket(banks[name], centers[name], bound, feasible, RESOLUTION,
                    lambda z: probe(name, z))
    except EvaluationLimit:
        exhausted = True
    phases.append(dict(phase="Main scan and refinement", cap=1240, **forward.calls))

    def endpoints():
        return [summarize(name, banks[name], centers[name], bound, side)
                for name, side, bound in directions]

    before = sum(forward.calls.values())
    prior = forward.calls.copy()
    forward.limit = before + 600
    for row in endpoints():
        name, side = row["parameter"], row["side"]
        bound = dict(SIDES)[side]
        try:
            if (exhausted or row["reason"] == SUPPLY or row["sampled_reentry"]
                    or (row["gap"] and row["gap"] > RESOLUTION)):
                bracket(banks[name], centers[name], bound, passing, RESERVE_RESOLUTION,
                        lambda z: probe(name, z))
            if row["supply_gap"] and (row["supply_gap"] > RESOLUTION or row["reason"] == SUPPLY
                                      or row["sampled_reentry"]):
                bracket(banks[name], centers[name], bound, feasible, RESERVE_RESOLUTION,
                        lambda z: probe(name, z))
        except EvaluationLimit:
            break
    phases.append(dict(phase="Conditional reserve", cap=600,
                       **{key: forward.calls[key] - value for key, value in prior.items()}))
    rows = endpoints()
    write(output / "point_summary.tsv", [row for bank in banks.values()
                                         for _, row in sorted(bank.items())])
    write(output / "ranges.tsv", rows)

    replay_model = open_culture(source)
    replay = Forward(replay_model, 120)
    status, _, details = replay.evaluate(base)
    if status != "Verified":
        raise ArithmeticError("The baseline failed in the independent replay")
    independently = evaluator(replay, replay_model, base, observations(replay_model, details), labels)
    checks = []
    for row in rows:
        name = row["parameter"]
        for field in ("inside_coordinate", "outside_coordinate"):
            coord = row[field]
            if coord == "":
                continue
            saved = banks[name][coord]
            point = independently(name, coord)
            categorical = ("status", "supply_constraint", *(k + "_sample" for k in TOLERANCES))
            same = all(saved[key] == point[key] for key in categorical)
            scalars = ("value", "donor_margin", *TOLERANCES)
            error = max((abs(saved[k] - point[k]) for k in scalars
                         if saved[k] != "" and point[k] != ""), default=0)
            checks.append(dict(parameter=name, side=row["side"], endpoint=field, value=point["value"],
                               status=point["status"], maximum_error=error,
                               passed=same and error <= 1e-12))
    write(output / "endpoint_replay.tsv", checks)
    phases.append(dict(phase="Independent endpoint replay", cap=120, **replay.calls))
    phases.insert(0, dict(phase="Baseline preflight", cap=40, supply=int(receipt["supply_evaluations"]),
                          prediction=int(receipt["prediction_evaluations"])))
    for row in phases:
        row["total"] = row["supply"] + row["prediction"]
        assert row["total"] <= row["cap"]
    write(output / "budget.tsv", phases)
    total = sum(row["total"] for row in phases)
    unresolved = sum(row["reason"] in ("Unresolved bracket", "Scan incomplete") for row in rows)
    assert total <= 2000 and len(rows) == 28
    write(output / "scan_receipt.tsv", [dict(
        status="Complete" if all(r["passed"] for r in checks) and not unresolved else "Unresolved",
        directions=len(rows), unresolved=unresolved, endpoint_replays=len(checks),
        passed_endpoint_replays=sum(r["passed"] for r in checks), total_evaluations=total,
        seed144_center_sha256=digest(preflight / "seed144_center.tsv")
    )])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "preflight", "output"):
        parser.add_argument(name, type=Path)
    scan(**vars(parser.parse_args()))

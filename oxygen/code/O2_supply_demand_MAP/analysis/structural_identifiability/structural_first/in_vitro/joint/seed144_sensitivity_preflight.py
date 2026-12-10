"""Validate the original production mechanisms under the frozen V7 design."""

import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np

from audit import independent
from prediction_sensitivity import Forward, changes, observations, sample_manifest, verified_baseline
from records import digest, read, write
from support_bootstrap import load_vector, open_culture


def seed_vector(model, best, raw):
    par = model.par
    names = par.names[:14]
    if [row["parameter"] for row in raw] != names:
        raise ValueError("The seed export must match all 14 registered mechanism slots")
    values = np.array([float(row["natural"]) for row in raw])
    if not np.array_equal(values, [float.fromhex(row["hexadecimal"]) for row in raw]):
        raise ValueError("The full-precision seed export failed the binary identity check")
    low, high = par.lo[:14], par.hi[:14]
    # Allow only machine representation differences at the same physical bound.
    unit_roundoff = 4 * np.finfo(float).eps
    outside = (values < low - np.abs(low) * unit_roundoff) | (
        values > high + np.abs(high) * unit_roundoff
    )
    point = best.copy()
    if not outside.any():
        native, _ = par.unpack(best)
        candidate = native[par.slots].copy()
        candidate[:14] = values
        point[:14] = par.normal(candidate)[:14]
    used, _ = par.unpack(point)
    original, _ = par.unpack(best)
    write_rows = [
        dict(parameter=name, seed144=value, effective_v7_value="" if outside.any() else used[slot],
             v7_joint_value=original[slot], lower=a, upper=b, within_domain=not bad)
        for name, value, slot, a, b, bad in zip(names, values, par.slots, low, high, outside)
    ]
    if outside.any():
        return None, write_rows
    np.testing.assert_allclose(used[par.slots[:14]], values, rtol=4e-15, atol=0)
    np.testing.assert_array_equal(np.delete(used, par.slots[:14]),
                                  np.delete(original, par.slots[:14]))
    return point, write_rows


def supply_keys(inputs):
    graph = read(inputs / "passages.tsv")
    positions = {row["passage_id"]: i for i, row in enumerate(graph)}
    demands = defaultdict(float)
    for row in graph[:-4]:
        parent = row["donor_passage"]
        if parent:
            key = (positions[parent], round(20 * float(row["donor_model_day"])))
            demands[key] += float(row["fixed_seed_live_objects"])
    receipts = read(inputs / "supplies.tsv")
    keys = [(positions[row["donor"]], int(row["tick"])) for row in receipts]
    archived = [float(row["demand_cells"]) for row in receipts]
    if keys != sorted(demands) or [demands[key] for key in keys] != archived:
        raise ValueError("The donor-margin order or historical demands failed the graph audit")
    return [(f"P{position + 1:03d}", tick / 20, graph[position]["cohort"],
             graph[position]["oxygen_pct"], demand)
            for (position, tick), demand in zip(keys, archived)]


def preflight(source, bootstrap, refined, seed, output):
    output.mkdir(parents=True, exist_ok=False)
    checks = []
    calls = None
    status = "Technical preflight failure"
    reason = ""
    try:
        inputs = source / "inputs"
        if any(digest(inputs / row["file"]) != row["sha256"]
               for row in read(inputs / "checksums.tsv")):
            raise ValueError("Frozen V7 input checksum mismatch")
        baseline = source / "F16_w1/baseline/best.tsv"
        receipt, = read(refined / "run_receipt.tsv")
        if digest(baseline) != receipt["baseline_sha256"]:
            raise ValueError("The V7 baseline hash differs from the refined scan receipt")
        model = open_culture(source)
        calls = Forward(model, 40)
        _, manifest = sample_manifest(model)
        if manifest != read(refined / "sample_index.tsv"):
            raise ValueError("The V7 observation order differs from the archived scan")
        write(output / "sample_index.tsv", manifest)
        best = load_vector(model, baseline)
        _, checks, flow_hash = verified_baseline(calls, source, bootstrap, best)
        if flow_hash != receipt["measured_flow_sha256"] or not all(row["passed"] for row in checks):
            raise ValueError("The V7 archived baseline did not reproduce")

        point, mapping = seed_vector(model, best, read(seed))
        write(output / "mechanism_mapping.tsv", mapping)
        if point is None:
            status = "Seed144 outside V7 domain"
            reason = ", ".join(row["parameter"] for row in mapping if not row["within_domain"])
            return
        keys = supply_keys(inputs)
        calls.calls["supply"] += 2
        margins, _ = model.supply(point)
        repeat, _ = model.supply(point.copy())
        if margins.shape != (110,) or not np.isfinite(margins).all():
            raise ArithmeticError("Incomplete or nonfinite seed144 donor margins")
        np.testing.assert_allclose(margins, repeat, rtol=0, atol=1e-12)
        supply = [
            dict(constraint=f"S{i:03d}", passage=passage, model_day=day, cohort=cohort,
                 oxygen_pct=oxygen, required_cells=demand, predicted_live_cells=(1 + margin) * demand,
                 missing_cells=max(0, -margin * demand), relative_margin=margin,
                 repeated_relative_margin=replayed, feasible=margin >= 0)
            for i, ((passage, day, cohort, oxygen, demand), margin, replayed)
            in enumerate(zip(keys, margins, repeat), 1)
        ]
        write(output / "seed144_supply.tsv", supply)
        failed = [row for row in supply if not row["feasible"]]
        if failed:
            worst = min(failed, key=lambda row: row["relative_margin"])
            status = "Seed144 infeasible under V7 donor constraints"
            reason = (f'{len(failed)}/110 deficits. Tightest: {worst["constraint"]}, '
                      f'{worst["passage"]}, relative margin {worst["relative_margin"]:.9g}.')
            return

        models = []
        for x in (point, point.copy()):
            calls.calls["prediction"] += 1
            _, details = model.evaluate(x, 16)
            models.append(observations(model, details))
        for readout, delta in changes(*models).items():
            err = float(np.abs(delta).max())
            checks.append(dict(check=f"Seed144 repeated {readout} prediction", error=err,
                               tolerance=1e-12, passed=err <= 1e-12))
        parts = independent(model, point, 16, 1, details)
        for readout, score in parts.items():
            err = abs(score - details["parts"][readout])
            checks.append(dict(check=f"Seed144 independently scored {readout}", error=err,
                               tolerance=1e-6, passed=err <= 1e-6))
        if not all(row["passed"] for row in checks):
            raise ArithmeticError("The seed144 prediction replay failed")
        write(output / "seed144_center.tsv", [{f"x_{name}": value
                                              for name, value in zip(model.par.names, point)}])
        status = "Baseline passed"
    except (ArithmeticError, OSError, ValueError, AssertionError) as error:
        reason = str(error)
        raise
    finally:
        if checks:
            write(output / "validation.tsv", checks)
        counts = calls.calls if calls else {"supply": 0, "prediction": 0}
        write(output / "preflight_receipt.tsv", [
            dict(status=status, reason=reason, supply_evaluations=counts["supply"],
                 prediction_evaluations=counts["prediction"], total_evaluations=sum(counts.values()),
                 seed144_export_sha256=digest(seed))
        ])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "bootstrap", "refined", "seed", "output"):
        parser.add_argument(name, type=Path)
    preflight(**vars(parser.parse_args()))

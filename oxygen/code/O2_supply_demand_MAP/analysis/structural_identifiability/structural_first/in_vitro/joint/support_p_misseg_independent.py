"""Independently confirm the archived lower p_misseg anchor with 399 V7 pairs."""

import argparse
import fcntl
from hashlib import sha256
import os
from pathlib import Path
from shutil import copyfile
from time import process_time

import numpy as np

from fit import saved
from records import digest, read, write
from support_alpha_recovery import verify_hashes
from support_bootstrap import (
    NEST, TOTAL, WAVE, draw, exact_score, execute, generator, load_vector, open_culture,
    outcomes, qualified, seed_manifest, summary, wave_gate,
)
from support_endpoints import TOL, native
from support_priority_recovery import frozen_observations
from support_priority_recovery_stage2 import SIDE_KEYS, side_key, sides
from support_priority_recovery_stage3 import V7_CPU_HOURS, replay_sides


ANCHOR = "b023_2_p_misseg"
TARGET = ("p_misseg", "Lower")
TARGET_VALUE = 0.009400952216143225
REPLICATES = 399
NAMESPACE = "20261203-v7-p-misseg-lower-independent-399-v1"
DECISIVE = {"Excluded", "Retained"}


def verify_inputs(source, stage3, previous, stage3_manifest, previous_manifest):
    verify_hashes(source, stage3, stage3_manifest)
    for line in previous_manifest.read_text().splitlines():
        checksum, relative = line.split("  ", 1)
        if digest(previous / relative) != checksum:
            raise ValueError(f"The sealed midpoint review changed: {relative}")
    receipt, = read(previous / "run_receipt.tsv")
    if receipt["status"] != "Complete" or receipt["unresolved_directions"] != "17":
        raise ValueError("The completed midpoint review with 17 unresolved directions is required")


def replay_generator(model, base, original, old):
    spec, = read(original / "design.tsv")
    if (old["decision"] != "Inconclusive" or int(old["processed"]) != TOTAL
            or any(spec[k] != old[k] for k in spec) or spec["parameter"] != TARGET[0]
            or float(spec["fixed_value"]) != TARGET_VALUE or spec["nflow"] != "16" or spec["weight"] != "1"):
        raise ValueError("The generating fit is not the approved historical anchor")
    for name, field in (("generator.tsv", "generator_hash"), ("seeds.tsv", "seed_hash")):
        if digest(original / name) != spec[field]:
            raise ValueError(f"The archived {name} failed its checksum")
    if sha256(model.mass.tobytes()).hexdigest() != spec["flow_hash"]:
        raise ValueError("The original 16 fixed flow distributions did not replay")
    x = load_vector(model, original / "generator.tsv")
    accepted, agrees = qualified(model, read(original / "null_attempts.tsv"))
    if not agrees or not np.array_equal(x, saved(model, accepted)):
        raise ValueError("The archived observed fit did not reproduce its qualified starts")
    coordinate = float(spec["coordinate"])
    if (x[model.par.indices[TARGET[0]]] != coordinate
            or abs(native(model, base, TARGET[0], coordinate) - TARGET_VALUE) > 1e-12):
        raise ValueError("The original fixed coordinate did not replay")
    baseline, baseline_error, _ = exact_score(model, base)
    constrained, constrained_error, _ = exact_score(model, x)
    for actual, field in ((baseline, "observed_baseline"), (constrained, "observed_restricted"),
                          (constrained - baseline, "observed_rise")):
        if abs(actual - float(spec[field])) > NEST:
            raise ArithmeticError(f"The archived {field} did not replay")
    margin = min(model.supply(x)[0])
    if constrained < baseline - NEST or margin < 0 or min(model.supply(base)[0]) < 0:
        raise ArithmeticError("The observed fit did not meet nesting and supply checks")
    seed = read(original / "seeds.tsv")[0]
    if seed["replicate"] != "1":
        raise ValueError("The first historical seed is missing")
    folder = original / "draws/001"
    pair, = read(folder / "pair.tsv")
    frozen = frozen_observations(model, folder, pair["dataset_hash"])
    regenerated = draw(model, generator(model, x), seed["entropy"])
    count_error = float(np.max(np.abs(frozen[0] - regenerated[0])))
    if count_error > 1e-9 or any(not np.array_equal(a, b) for a, b in zip(frozen[1:], regenerated[1:3])):
        raise ArithmeticError("The historical draw did not replay")
    return spec, dict(
        anchor=ANCHOR, fixed_value=TARGET_VALUE, baseline=baseline, restricted=constrained,
        observed_rise=constrained - baseline, largest_independent_error=max(baseline_error, constrained_error),
        minimum_restricted_supply_margin=margin, historical_draw=1, historical_count_error=count_error,
        historical_death_and_karyotype_exact=True, flow_sha256=spec["flow_hash"],
    )


def freeze_seeds(anchor, spec, directories):
    seeds = seed_manifest(TARGET[0], float(spec["coordinate"]), total=REPLICATES, namespace=NAMESPACE)
    entropy = {r["entropy"] for r in seeds}
    if len(entropy) != REPLICATES:
        raise ValueError("The independent seed manifest contains duplicates")
    for directory in directories:
        for path in directory.rglob("seeds.tsv"):
            if entropy.intersection(r["entropy"] for r in read(path)):
                raise ValueError(f"The independent seeds overlap the archived ledger {path}")
    path = anchor / "seeds.tsv"
    if path.exists():
        if read(path) != [dict(row, replicate=str(row["replicate"])) for row in seeds]:
            raise ValueError("The frozen independent seeds changed")
    else:
        write(path, seeds)
    return digest(path)


def update_evidence(previous, output, before, after, points, result, *, phase="independent_review",
                    target=TARGET, tracked_directions=17):
    old = {side_key(row): row for row in before}
    new = {side_key(row): row for row in after}
    if any(old[key] != new[key] for key in old.keys() - {target}):
        raise ValueError("An out-of-scope endpoint changed")
    reviewed = {key for key, row in old.items() if row["status"] == "Unresolved"}
    sign = -1 if target[1] == "Lower" else 1
    relevant = [p for p in points if p["parameter"] == target[0] and
                sign * (float(p["coordinate"]) - float(old[target]["estimate_coordinate"])) > TOL]
    rows = []
    for previous_row in read(previous / "direction_evidence.tsv"):
        key = side_key(previous_row)
        if key not in reviewed:
            continue
        row = dict(previous_row)
        for field in SIDE_KEYS:
            label = "normalized_width" if field == "width" else field
            row[f"before_{phase}_{label}"] = old[key][field]
            row[f"current_{label}"] = new[key][field]
        for field in ("anchor", "fixed_value", "decision", "processed", "verified", "unresolved", "unrun", "exceedances"):
            row[f"{phase}_{field}"] = result[field] if key == target else ""
        if key == target:
            row["excluded_anchors"] = sum(p["decision"] == "Excluded" for p in relevant)
            row["retained_anchors"] = sum(p["decision"] == "Retained" for p in relevant)
            row["inconclusive_anchors"] = sum(p["decision"] not in DECISIVE for p in relevant)
            if row["representative_anchor"] == result["anchor"]:
                row["representative_decision"] = result["decision"]
        rows.append(row)
    if len(rows) != tracked_directions or {side_key(row) for row in rows} != reviewed:
        raise ValueError(f"The evidence update must cover {tracked_directions} previously unresolved directions")
    write(output / "direction_evidence.tsv", rows)


def run(source, archive, stage3, previous, stage3_manifest, previous_manifest, output):
    output.mkdir(parents=True, exist_ok=True)
    with (output / ".independent.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if (output / "run_receipt.tsv").exists():
            raise ValueError("The independent review already completed")
        manifests = {p: digest(p) for p in (stage3_manifest, previous_manifest)}
        verify_inputs(source, stage3, previous, stage3_manifest, previous_manifest)
        points = read(previous / "tested_values.tsv")
        old, = (p for p in points if p["anchor"] == ANCHOR)
        model = open_culture(source)
        base = load_vector(model, source / "F16_w1/baseline/best.tsv")
        grid = read(source / "F16_w1/profile_summary.tsv")
        before = sides(model, base, grid, points)
        replay_sides(previous, before)
        target = next(row for row in before if side_key(row) == TARGET)
        coordinate = float(old["coordinate"])
        if target["status"] != "Unresolved" or not (
            float(target["excluded_coordinate"]) < coordinate < float(target["retained_coordinate"])
        ):
            raise ValueError("The anchor is outside the approved unresolved lower bracket")

        original = archive / "anchors" / ANCHOR
        old_files = {p: digest(p) for p in (original / "design.tsv", original / "generator.tsv", original / "seeds.tsv",
                                           original / "solver_scaling.tsv", original / "null_attempts.tsv")}
        started = process_time()
        spec, replay = replay_generator(model, base, original, old)
        write(output / "observed_replay.tsv", [replay])
        write(output / "historical_199_summary.tsv", [old])
        anchor = output / "anchors" / ANCHOR
        checksum = freeze_seeds(anchor, spec, (archive, stage3, previous))
        for name in ("generator.tsv", "solver_scaling.tsv"):
            target_file = anchor / name
            if not target_file.exists():
                copyfile(original / name, target_file)
            if digest(target_file) != old_files[original / name]:
                raise ValueError(f"The independent run's frozen {name} changed")
        write(anchor / "design.tsv", [dict(spec, seed_hash=checksum)])
        write(output / "seed_receipt.tsv", [dict(namespace=NAMESPACE, replicates=REPLICATES, seed_sha256=checksum)])
        prep_path = output / "preparation_cost.tsv"
        if not prep_path.exists():
            write(prep_path, [dict(core_hours=(process_time() - started) / 3600)])
        prep = float(read(prep_path)[0]["core_hours"])
        budget = V7_CPU_HOURS - prep
        print(f"Replayed observed generator at {TARGET_VALUE:.17g} and froze {REPLICATES} independent seeds", flush=True)

        workers = int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
        gate_path = output / "first_wave_gate.tsv"
        if not gate_path.exists():
            execute(source, [anchor], WAVE, budget, total=REPLICATES, workers=workers)
            wave_gate([anchor], gate_path, budget, total=REPLICATES)
        gate, = read(gate_path)
        released = gate["batch_passed"] == "True"
        projected = float(gate["projected_core_hours"]) + prep
        write(output / "release_receipt.tsv", [dict(
            anchor=ANCHOR, processed=gate["processed"], verified=gate["verified"], released=released,
            planned_replicates=REPLICATES, projected_core_hours=projected, budget_core_hours=V7_CPU_HOURS,
        )])
        print(f"First wave {gate['verified']}/{gate['processed']} verified. Projected {projected:.3f} core-hours. Continue: {released}", flush=True)
        if released:
            execute(source, [anchor], REPLICATES, budget, total=REPLICATES, workers=workers)
        result = summary(anchor, total=REPLICATES)
        ids = {int(row["replicate"]) for row in outcomes(anchor)}
        if (len(ids) != result["processed"] or not ids <= set(range(1, REPLICATES + 1))
                or (not released and any(i > WAVE for i in ids)) or digest(anchor / "seeds.tsv") != checksum):
            raise ValueError("The independent run exceeded the frozen release")

        if any(digest(p) != h for p, h in {**old_files, **manifests}.items()):
            raise ValueError("A sealed input changed during the independent review")
        verify_inputs(source, stage3, previous, stage3_manifest, previous_manifest)
        updated = [result if p["anchor"] == ANCHOR and result["decision"] in DECISIVE else p for p in points]
        after = sides(model, base, grid, updated)
        write(output / "anchor_results.tsv", [result])
        write(output / "tested_values.tsv", updated)
        write(output / "endpoint_status.tsv", after)
        update_evidence(previous, output, before, after, updated, result)
        reason = "Stopped at the first-wave quality or cost gate"
        if released:
            if result["processed"] == REPLICATES:
                reason = "Completed all 399 independent pairs"
            elif result["unresolved"] >= 10:
                reason = "Stopped at the V7 unresolved-pair threshold"
            else:
                reason = "Stopped at the V7 CPU accounting threshold"
        write(output / "run_receipt.tsv", [dict(
            status="Complete", planned_pairs=REPLICATES, processed_pairs=result["processed"],
            verified_pairs=result["verified"], unresolved_pairs=result["unresolved"], unrun_pairs=result["unrun"],
            exceedances=result["exceedances"], decision=result["decision"], stop_reason=reason,
            core_hours=prep + float(result["core_hours"]), workers=workers, directions_reviewed=17,
            unresolved_directions=sum(r["status"] == "Unresolved" for r in after),
            buffer_beta_new_pairs=0, mu_hp_new_pairs=0, O2_crit_new_pairs=0,
        )])
        print(f"Independent review complete. Decision: {result['decision']}. {reason}.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    fields = ("source", "archive", "stage3", "previous", "stage3_manifest", "previous_manifest", "output")
    for field in fields:
        parser.add_argument(field, type=Path)
    args = parser.parse_args()
    run(*(getattr(args, field).resolve() for field in fields))

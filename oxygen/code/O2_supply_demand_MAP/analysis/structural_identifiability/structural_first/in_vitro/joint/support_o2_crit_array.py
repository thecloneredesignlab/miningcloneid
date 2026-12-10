"""Calibrate one V7 O2_crit anchor with a single-core Slurm task per pair."""

import argparse
from contextlib import contextmanager
import fcntl
import os
from pathlib import Path
from time import process_time

from records import digest, read, write
from support_alpha_recovery import verify_hashes
from support_bootstrap import TOTAL, initialize, load_vector, open_culture, outcomes, prepare_anchor, summarize_draws, task
from support_endpoints import TOL, native
from support_p_misseg_frozen_recovery import verify_archive
from support_p_misseg_independent import update_evidence
from support_priority_recovery_stage2 import side_key, sides
from support_priority_recovery_stage3 import replay_sides


TARGET = ("O2_crit", "Lower")
ANCHOR = "o2_crit_lower_array_anchor"
TARGET_VALUE = 2.29768510346
FAILURE_STOP = 10
FAILURE_STATES = {"unresolved", "technical_failure"}


def frozen_context(source, stage3, previous, stage3_manifest, previous_manifest):
    verify_hashes(source, stage3, stage3_manifest)
    verify_archive(previous, previous_manifest)
    prior, = read(previous / "run_receipt.tsv")
    if (prior["status"], prior["recovery_decision"], prior["decision"], prior["unresolved_directions"]) != (
        "Complete", "Excluded", "Inconclusive", "16"
    ):
        raise ValueError("The sealed O2_crit gap review is required")
    model = open_culture(source)
    base = load_vector(model, source / "F16_w1/baseline/best.tsv")
    grid = read(source / "F16_w1/profile_summary.tsv")
    points = read(previous / "tested_values.tsv")
    before = sides(model, base, grid, points)
    replay_sides(previous, before)
    return model, base, grid, points, before


def prepare(source, archive, stage3, previous, stage3_manifest, previous_manifest, output):
    started = process_time()
    model, base, _, points, before = frozen_context(source, stage3, previous, stage3_manifest, previous_manifest)
    bracket = next(row for row in before if side_key(row) == TARGET)
    coordinate = float(bracket["retained_coordinate"]) - 1 / 120
    value = native(model, base, TARGET[0], coordinate)
    if (abs(value - TARGET_VALUE) > 1e-10 or bracket["status"] != "Unresolved"
            or not float(bracket["excluded_coordinate"]) < coordinate < float(bracket["retained_coordinate"])
            or any(p["parameter"] == TARGET[0] and abs(float(p["coordinate"]) - coordinate) < TOL for p in points)):
        raise ValueError("The exact approved anchor does not match the sealed lower bracket")
    prep_path = output / "preparation.tsv"
    if prep_path.exists():
        raise ValueError("The array preparation already completed")
    anchor = output / "anchors" / ANCHOR
    if not prepare_anchor(model, source, anchor, TARGET[0], value, coordinate):
        write(prep_path, [dict(status="Observed fit unresolved", anchor=ANCHOR, fixed_value=value,
                               coordinate=coordinate, seeds=0, seed_sha256="", cpu_seconds=process_time() - started)])
        return
    design, = read(anchor / "design.tsv")
    seeds = read(anchor / "seeds.tsv")
    entropy = {row["entropy"] for row in seeds}
    if (len(entropy) != TOTAL or [int(row["replicate"]) for row in seeds] != list(range(1, TOTAL + 1))
            or digest(anchor / "seeds.tsv") != design["seed_hash"]):
        raise ValueError("The 199-seed manifest failed verification")
    archives = [*archive.glob("anchors/*/seeds.tsv"), *stage3.glob("anchors/*/seeds.tsv"),
                *previous.glob("anchors/*/seeds.tsv"),
                *previous.parent.glob("20261202_v7_buffer_beta_upper_midpoints_01/midpoint_*/anchors/*/seeds.tsv"),
                *previous.parent.glob("20261203_v7_p_misseg_lower_independent399_01/anchors/*/seeds.tsv"),
                *previous.parent.glob("20261203_v7_o2_crit_lower_single_anchor_01/anchors/*/seeds.tsv")]
    for path in archives:
        if entropy.intersection(row["entropy"] for row in read(path)):
            raise ValueError(f"The new seeds overlap {path.parent.name}")
    write(prep_path, [dict(status="Ready", anchor=ANCHOR, fixed_value=value, coordinate=coordinate,
                           seeds=TOTAL, seed_sha256=design["seed_hash"], cpu_seconds=process_time() - started)])
    print(f"Verified the observed fit at {value:.17g} and froze all {TOTAL} seeds", flush=True)


@contextmanager
def locked_ledger(output):
    path = output / "admission.tsv"
    with (output / ".admission.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        rows = {int(row["replicate"]): row for row in read(path)} if path.exists() else {}
        yield rows
        write(path, [rows[i] for i in sorted(rows)])


def admit(output, replicate, job_id, *, stop_at_failures=True):
    with locked_ledger(output) as rows:
        if replicate in rows:
            raise ValueError(f"The array index already has an admission record: {replicate}")
        failures = sum(row["state"] in FAILURE_STATES for row in rows.values())
        status = "stopped_before_fit" if stop_at_failures and failures >= FAILURE_STOP else "admitted"
        rows[replicate] = dict(replicate=replicate, job_id=job_id, failures_before_admission=failures, state=status)
    return status == "admitted"


def record_pair_state(output, replicate, status, *, warn_only=False):
    with locked_ledger(output) as rows:
        if rows[replicate]["state"] != "admitted":
            raise ValueError(f"The fit task did not have admission: {replicate}")
        rows[replicate]["state"] = status
        if warn_only and status in FAILURE_STATES:
            failures = sum(row["state"] in FAILURE_STATES for row in rows.values())
            if failures == FAILURE_STOP:
                print(f"Warning: {failures} unresolved or technical pairs; admissions continue", flush=True)


def run_pair(source, output, replicate, *, stop_at_failures=True):
    prepared, = read(output / "preparation.tsv")
    total = int(prepared.get("denominator", TOTAL))
    if prepared["status"] != "Ready" or int(prepared["seeds"]) != total or not 1 <= replicate <= total:
        raise ValueError("The array task does not match the frozen preparation and index range")
    anchor = output / "anchors" / prepared["anchor"]
    job_id = os.environ.get("SLURM_JOB_ID", "")
    if not admit(output, replicate, job_id, stop_at_failures=stop_at_failures):
        print(f"Pair {replicate} stopped before fitting at the unresolved-pair threshold", flush=True)
        return
    try:
        if digest(anchor / "seeds.tsv") != prepared["seed_sha256"]:
            raise ValueError("The seed manifest changed after preparation")
        initialize(source)
        result = task((source, anchor, replicate))
    except Exception:
        record_pair_state(output, replicate, "technical_failure", warn_only=not stop_at_failures)
        raise
    record_pair_state(output, replicate, result["status"], warn_only=not stop_at_failures)
    print(f"Pair {replicate}: {result['status']}, {float(result['cpu_seconds']):.2f} CPU seconds", flush=True)


def collect_pairs(output, prepared, template):
    name = prepared["anchor"]
    anchor = output / "anchors" / name
    total = int(prepared.get("denominator", TOTAL))
    accounting = []
    if prepared["status"] == "Ready":
        spec, = read(anchor / "design.tsv")
        if digest(anchor / "seeds.tsv") != prepared["seed_sha256"] or spec["seed_hash"] != prepared["seed_sha256"]:
            raise ValueError("The frozen seed binding changed at collection")
        draws = outcomes(anchor)
        pairs = {int(row["replicate"]): row for row in draws}
        ledger_path = output / "admission.tsv"
        ledger = {int(row["replicate"]): row for row in read(ledger_path)} if ledger_path.exists() else {}
        if len(pairs) != len(draws) or not pairs.keys() <= ledger.keys() or not ledger.keys() <= set(range(1, total + 1)):
            raise ValueError("Array pair indices or admission records do not agree")
        for i in range(1, total + 1):
            entry = ledger.get(i, {})
            pair = pairs.get(i)
            state = entry.get("state", "missing_before_admission")
            if pair:
                sample = anchor / "draws" / f"{i:03d}" / "observations.tsv"
                if state == "stopped_before_fit" or digest(sample) != pair["dataset_hash"] or pair["flow_hash"] != spec["flow_hash"]:
                    raise ValueError(f"The frozen pair binding changed: {i}")
                disposition = pair["status"]
            elif state in {"admitted", "technical_failure"}:
                disposition = "unresolved_technical"
                draws.append(dict(status="unresolved", cpu_seconds=0))
            elif state in {"verified", "unresolved"}:
                raise ValueError(f"A recorded pair outcome is missing: {i}")
            else:
                disposition = "unrun"
            accounting.append(dict(replicate=i, job_id=entry.get("job_id", ""), admission_state=state,
                                   disposition=disposition, cpu_seconds=pair["cpu_seconds"] if pair else ""))
        result = summarize_draws(name, spec, draws, total=total)
        write(anchor / "calibration.tsv", [result])
        reason = f"All {total} pairs reached an outcome" if not result["unrun"] else "Some array tasks remained unrun"
        write(output / "array_outcomes.tsv", accounting)
    elif prepared["status"] == "Observed fit unresolved":
        result = dict.fromkeys(template, "")
        result.update(anchor=name, parameter=prepared.get("parameter", TARGET[0]),
                      fixed_value=prepared["fixed_value"], coordinate=prepared["coordinate"],
                      processed=0, verified=0, unresolved=0, unrun=total, exceedances=0,
                      decision=prepared["status"], core_hours=0)
        reason = "The observed constrained fit did not qualify"
    else:
        raise ValueError("The array does not have a valid preparation receipt")
    if result["processed"] + result["unrun"] != total:
        raise ValueError("The final calibration must use its registered denominator")
    return result, accounting, reason


def collect(source, stage3, previous, stage3_manifest, previous_manifest, output):
    model, base, grid, points, before = frozen_context(source, stage3, previous, stage3_manifest, previous_manifest)
    prepared, = read(output / "preparation.tsv")
    result, accounting, reason = collect_pairs(output, prepared, points[0])
    updated = [*points, result]
    after = sides(model, base, grid, updated)
    write(output / "anchor_results.tsv", [result])
    write(output / "tested_values.tsv", updated)
    write(output / "endpoint_status.tsv", after)
    update_evidence(previous, output, before, after, updated, result, phase="o2_crit_array_review",
                    target=TARGET, tracked_directions=16)
    write(output / "run_receipt.tsv", [dict(
        status="Complete", anchor=ANCHOR, fixed_value=prepared["fixed_value"], planned_pairs=TOTAL,
        processed_pairs=result["processed"], verified_pairs=result["verified"], unresolved_pairs=result["unresolved"],
        unrun_pairs=result["unrun"], exceedances=result["exceedances"], decision=result["decision"], stop_reason=reason,
        stopped_before_fitting=sum(row["admission_state"] == "stopped_before_fit" for row in accounting),
        technical_failures=sum(row["disposition"] == "unresolved_technical" for row in accounting),
        recorded_core_hours=float(prepared["cpu_seconds"]) / 3600 + float(result["core_hours"]),
        directions_reviewed=16, unresolved_directions=sum(row["status"] == "Unresolved" for row in after),
        buffer_beta_new_pairs=0, mu_hp_new_pairs=0,
    )])
    print(f"Collected {result['processed']} of {TOTAL} pairs. Decision: {result['decision']}.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="phase", required=True)
    common = ("source", "stage3", "previous", "stage3_manifest", "previous_manifest", "output")
    for phase, fields in (("prepare", ("archive", *common)), ("pair", ("source", "output")), ("collect", common)):
        mode = modes.add_parser(phase)
        for field in fields:
            mode.add_argument(field, type=Path)
    args = parser.parse_args()
    if args.phase == "pair":
        run_pair(args.source, args.output, int(os.environ["SLURM_ARRAY_TASK_ID"]))
    elif args.phase == "prepare":
        prepare(args.source, args.archive, *(getattr(args, field) for field in common[1:]))
    else:
        collect(*(getattr(args, field) for field in common))

"""Recover the registered V6 frozen pairs for the V7 reference."""

import argparse
import os
from pathlib import Path

import calibrate_bootstrap as batch
from bootstrap_pilot import bound_observations
from recover_bootstrap_pairs import Case
from scan import ARCHIVES, cpu, digest, read, write
from v6_endpoint_route_recovery import confirm_start_separation, first_reserve
from v6_pair_array import ArrayRefits, locked, pair_dir
from v6_precision_followup import STATIC_FILES
from v6_seven_recovery import (FROZEN_PAIR_FILES, LEDGERS, copy_inputs, pair_folder,
                              replay_endpoint, result_row, validate_result)
from v6_target_recovery import accounting


OUT = ARCHIVES / "20261205_v6_v7_reference_01"
RECOVERY = OUT / "recovery"
PREVIOUS = ARCHIVES / "20261205_v6_endpoint_routes_01"
RAW = ARCHIVES / "20261204_v6_remaining_confirmation_01"
HARD = "a81_p_mis_base_lower"
HARD_SEED = "2046120404811488"
MATCHED = ((23, "a23_buffer_smax_upper", "buffer_smax", .87, 85, None),
           (12, "a12_p_wgd_upper", "p_wgd", .98, 4, {231, 274, 345, 712}))
COUNT = 90
SOURCE_FILES = (*FROZEN_PAIR_FILES, "start_failures.tsv", "execution.tsv",
                "ROUTE.sha256", "route_pair.tsv", "route_execution.tsv",
                "hard_case_gradient_time_gate.tsv")


def stage_dir(stage=1):
    assert stage == 1
    return RECOVERY / "stage_01"


def frozen_by(final, seal):
    entries = {name: sha for sha, name in batch.seal(final)}
    assert digest(seal) == entries[str(seal.relative_to(final.parent))]
    batch.check_seal(seal)


def frozen_anchor(anchor, source=None):
    sha = digest(anchor / "FREEZE.sha256")
    frozen_by(anchor.parents[1] / "FINAL.sha256", anchor / "FREEZE.sha256")
    if source is not None:
        entries = {name: value for value, name in batch.seal(source / "FREEZE.sha256")}
        for name in STATIC_FILES:
            assert digest(anchor / name) == entries[name]
            if (source / name).is_file():
                assert digest(source / name) == entries[name]
    return sha


def source_task(anchor, source, slot, fixed, coordinate, seal, kind):
    index = int(slot["replicate"])
    return dict(source_archive=anchor.parents[1].name, source_anchor=anchor.name,
                source=str(source.relative_to(ARCHIVES)), parameter=slot["parameter"],
                value=fixed, coordinate=coordinate, replicate=index, seed=slot["seed"],
                rng_state_sha256=slot["state_sha256"], block="Fresh",
                anchor_seal_sha256=seal, source_kind=kind)


def source_rows(stage=1):
    """Enumerate 90 registered fresh slots using only sealed cohort metadata."""
    stage_dir(stage)
    recovery = PREVIOUS / "recovery/stage_01"
    frozen_by(PREVIOUS / "FINAL.sha256", recovery / "COLLECT.sha256")
    charge, = read(recovery / "accounting.tsv")
    assert charge["quality_pass"] == "True"
    repair, = [row for row in read(recovery / "recovery_results.tsv") if row["seed"] == HARD_SEED]
    assert (repair["source_anchor"], repair["replicate"], repair["new_status"]) == (HARD, "1488", "unresolved")
    source = pair_folder(recovery, repair)
    frozen_by(PREVIOUS / "FINAL.sha256", source / "ROUTE.sha256")
    anchor = RAW / "anchors" / HARD
    slot = read(anchor / "seed_manifest.tsv")[1487]
    assert slot["seed"] == HARD_SEED and int(slot["replicate"]) == 1488
    yield source_task(anchor, source, slot, repair["value"], .81, frozen_anchor(anchor), "Latest continuation")

    for look, label, name, coordinate, expected, fixed_indices in MATCHED:
        folder = PREVIOUS / "stages" / f"stage_{look:02d}"
        frozen_by(PREVIOUS / "FINAL.sha256", folder / "COLLECT.sha256")
        charge, = read(folder / "accounting.tsv")
        summary, = read(folder / "anchor_results.tsv")
        assert charge["quality_pass"] == "True" and int(charge["unresolved"]) == expected
        assert summary["parameter"] == name and float(summary["coordinate"]) == coordinate
        anchor = PREVIOUS / "anchors" / label
        parent = ARCHIVES / summary["packet"]
        parent_receipt, = read(anchor / "parent_evidence.tsv")
        assert parent_receipt["packet"] == summary["packet"]
        assert digest(parent / "FREEZE.sha256") == parent_receipt["seal_sha256"]
        anchor_seal = frozen_anchor(anchor, parent)
        assert anchor_seal == summary["input_sha256"]
        slots = read(anchor / "seed_manifest.tsv")
        assert [int(s["replicate"]) for s in slots] == list(range(1, int(summary["total"]) + 1))
        assert len(slots) == len({s["seed"] for s in slots}) == len({s["state_sha256"] for s in slots})
        dispositions = read(folder / "pair_dispositions.tsv")
        assert [int(row["replicate"]) for row in dispositions] == list(range(200, len(slots) + 1))
        unresolved = [row for row in dispositions if row["result"] == "unresolved"]
        assert len(unresolved) == expected == int(summary["fresh_unresolved"])
        if fixed_indices is not None:
            assert {int(row["replicate"]) for row in unresolved} == fixed_indices
        for row in unresolved:
            j = int(row["replicate"])
            slot = slots[j - 1]
            assert (row["anchor"], row["parameter"], row["seed"]) == (label, name, slot["seed"])
            assert row["admission"] == "unresolved"
            yield source_task(anchor, pair_dir(anchor, name, j), slot, summary["value"],
                              coordinate, anchor_seal, "Original pair")


def paths(task):
    anchor = ARCHIVES / task["source_archive"] / "anchors" / task["source_anchor"]
    return anchor, ARCHIVES / task["source"]


def validate_source(task, anchor, source):
    assert digest(anchor / "FREEZE.sha256") == task["anchor_seal_sha256"]
    j = int(task["replicate"])
    raw = pair_dir(anchor, task["parameter"], j)
    initial, = read(raw / "pair.tsv")
    batch.pair_receipt(anchor, initial)
    if task["source_kind"] == "Latest continuation":
        assert source != raw and task["seed"] == HARD_SEED
        batch.check_seal(source / "ROUTE.sha256")
        terminal, = read(source / "route_pair.tsv")
        assert digest(raw / "pair.tsv") == digest(source / "pair.tsv")
        assert digest(raw / "observations.tsv") == digest(source / "observations.tsv")
        assert (terminal["restricted_qualified_starts"], terminal["unrestricted_qualified_starts"]) == ("1", "2")
    else:
        assert source == raw
        terminal = initial
    assert terminal["status"] == initial["status"] == "unresolved"
    assert initial["observations_sha256"] == terminal["observations_sha256"]
    assert (terminal["seed"], int(terminal["replicate"]), terminal["parameter"], float(terminal["fixed_value"])) == (
        task["seed"], j, task["parameter"], float(task["value"]))
    validate_result(terminal, read(source / "nesting_receipts.tsv"))
    return terminal


def hashes(source):
    return {name: digest(source / name) if (source / name).is_file() else "" for name in SOURCE_FILES}


def source_columns(files):
    return {f"source_{name.lower().replace('.', '_')}_sha256": value for name, value in files.items()}


def manifest_rows(stage=1):
    result = []
    for task in source_rows(stage):
        anchor, source = paths(task)
        current = validate_source(task, anchor, source)
        sha = hashes(source)
        capacities = {arm: max(0, 2 - int(current[arm + "_qualified_starts"])) for arm in batch.ARMS}
        starts = {arm: first_reserve(source, arm) for arm in batch.ARMS}
        if task["source_anchor"] == HARD:
            assert starts["restricted"] == 7 and capacities == {"restricted": 1, "unrestricted": 0}
            capacities["restricted"] = 2
        result.append(dict(task_id=len(result) + 1, **task,
                           **{f"{arm}_requested": capacities[arm] for arm in batch.ARMS},
                           **{f"{arm}_first": starts[arm] for arm in batch.ARMS},
                           source_pair_sha256=sha["pair.tsv"], source_observations_sha256=sha["observations.tsv"],
                           source_arrays_sha256=current["observations_sha256"], **source_columns(sha)))
    assert len(result) == len({r["seed"] for r in result}) == len({r["rng_state_sha256"] for r in result}) == COUNT
    return result


def freeze(stage=1):
    folder = stage_dir(stage)
    with locked(folder / ".freeze.lock"):
        manifest, seal = folder / "task_manifest.tsv", folder / "PLAN.sha256"
        rows = manifest_rows(stage)
        if seal.is_file():
            batch.check_seal(seal)
            assert read(manifest) == [{key: str(value) for key, value in r.items()} for r in rows]
        else:
            write(manifest, rows)
            batch.write_seal(seal, [manifest])
        return read(manifest)


def build_fit(anchor, task, archived):
    if task["source_anchor"] == HARD:
        from v6_v7_reference_hard_repair import ReferenceHardCaseRefits
        return ReferenceHardCaseRefits(anchor, task, archived)
    return ArrayRefits(anchor, task["parameter"])


def execute(task, anchor, source, dest, current):
    began = cpu()
    ledgers = {name: read(source / name) for name in LEDGERS}
    copy_inputs(source, dest)
    for name, rows in ledgers.items():
        assert read(dest / name)[:len(rows)] == rows
    if (dest / "ROUTE.sha256").is_file():
        (dest / "ROUTE.sha256").replace(dest / "latest_prior_source_seal.txt")
    assert digest(dest / "pair.tsv") == task["source_pair_sha256"]
    assert digest(dest / "observations.tsv") == task["source_observations_sha256"]
    assert digest(dest / "observations_receipt.tsv") == task["source_observations_receipt_tsv_sha256"]
    archived = ledgers["refit_endpoints.tsv"]
    supplemental = read(dest / "refit_endpoints.tsv")[len(archived):]
    fit = build_fit(anchor, task, archived)
    fit.out = dest
    fit.new = read(dest / "refit_budget_ledger.tsv")
    slot = read(anchor / "seed_manifest.tsv")[int(task["replicate"]) - 1]
    assert (slot["seed"], slot["state_sha256"], fit.value) == (
        task["seed"], task["rng_state_sha256"], float(task["value"]))
    arrays, generated, checksum = batch.dataset(fit.model, fit.anchor, slot, dest)
    assert generated is None and checksum == current["observations_sha256"] == task["source_arrays_sha256"]
    case = Case(dict(slot, value=fit.value), arrays, dest)
    authorized = set()
    with bound_observations(fit.model, arrays):
        for entry in archived:
            replay_endpoint(fit, case, entry)
        initial = fit.audit_pair(case)
        assert initial["status"] == current["status"] and str(initial["nested"]) == current["nested"]
        assert all(initial[arm + "_qualified_starts"] == int(current[arm + "_qualified_starts"])
                   for arm in batch.ARMS)
        gate = task["source_anchor"] != HARD or fit.preflight_gate(case)
        for entry in supplemental:
            replay_endpoint(fit, case, entry)
        replay = fit.audit_pair(case)
        for arm in batch.ARMS:
            first = int(task[f"{arm}_first"])
            for reserve in range(first, first + int(task[f"{arm}_requested"])):
                attempt = f"{case.seed}_{arm[0]}_reserve_{reserve}"
                authorized.add((arm, attempt))
                if not gate or replay[arm + "_qualified_starts"] >= 2:
                    continue
                if all(row.get("attempt") != attempt for row in read(dest / "start_failures.tsv")):
                    fit.dispatch(case, arm, "reserve", reserve - 1)
                    replay = fit.audit_pair(case)
    previous = ledgers["dispatches.tsv"]
    after = read(dest / "dispatches.tsv")
    assert after[:len(previous)] == previous
    added = after[len(previous):]
    confirm_start_separation(fit, case, previous, added, authorized)
    assert gate or not added
    assert digest(dest / "observations.tsv") == task["source_observations_sha256"]
    validate_result(replay, read(dest / "nesting_receipts.tsv"))
    write(dest / "v7_pair.tsv", [dict(current, **replay)])
    reason = replay["reason"] if gate else "Hard-case feasibility and numerical gate failed"
    write(dest / "v7_execution.tsv", [result_row(task, checksum, replay["status"], replay["statistic"],
                                                  reason, len(added), cpu()-began)])
    write(dest / "v7_source_receipt.tsv", [dict(source=task["source"],
          pair_sha256=task["source_pair_sha256"], observation_file_sha256=task["source_observations_sha256"],
          observation_arrays_sha256=task["source_arrays_sha256"], route_seal_sha256=task["source_route_sha256_sha256"],
          gate_passed=gate)])
    batch.write_seal(dest / "V7_RECOVERY.sha256",
                     [p for p in dest.iterdir() if p.is_file() and p.suffix in (".tsv", ".txt")])


def run_pair(stage=1):
    folder = stage_dir(stage)
    batch.check_seal(folder / "PLAN.sha256")
    records = read(folder / "task_manifest.tsv")
    task_id = int(os.environ["SLURM_ARRAY_TASK_ID"])
    assert 1 <= task_id <= len(records) == COUNT
    assert all(os.environ.get(key) == "1" for key in ("SLURM_CPUS_PER_TASK", "OPENBLAS_NUM_THREADS",
                  "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"))
    task = records[task_id - 1]
    assert int(task["task_id"]) == task_id
    anchor, source = paths(task)
    assert all(task[key] == value for key, value in source_columns(hashes(source)).items())
    current = validate_source(task, anchor, source)
    dest = pair_folder(folder, task)
    with locked(folder / "locks" / f"{task_id}.lock"):
        if (dest / "V7_RECOVERY.sha256").is_file():
            batch.check_seal(dest / "V7_RECOVERY.sha256")
        else:
            execute(task, anchor, source, dest, current)


def collect(stage=1):
    folder = stage_dir(stage)
    with locked(folder / ".collect.lock"):
        output, seal = folder / "recovery_results.tsv", folder / "COLLECT.sha256"
        if seal.is_file():
            batch.check_seal(seal)
            return read(output)
        batch.check_seal(folder / "PLAN.sha256")
        tasks = read(folder / "task_manifest.tsv")
        job, = read(folder / "submission.tsv")
        assert len(tasks) == int(job["tasks"]) == COUNT
        charge = accounting(folder, job["array"], len(tasks))
        rows = []
        for task in tasks:
            dest = pair_folder(folder, task)
            if not (dest / "V7_RECOVERY.sha256").is_file():
                rows.append(result_row(task, task["source_arrays_sha256"], "unresolved", "",
                                       "No sealed recovery receipt"))
                continue
            batch.check_seal(dest / "V7_RECOVERY.sha256")
            summary, = read(dest / "v7_execution.tsv")
            row, = read(dest / "v7_pair.tsv")
            for key in ("task_id", "source_archive", "source_anchor", "parameter", "value", "replicate",
                        "seed", "block", "restricted_requested", "unrestricted_requested"):
                assert summary[key] == task[key]
            assert row["seed"] == summary["seed"] and row["status"] == summary["new_status"]
            assert row["statistic"] == summary["statistic"]
            assert row["observations_sha256"] == summary["observations_sha256"] == task["source_arrays_sha256"]
            assert digest(dest / "observations.tsv") == summary["file_sha256"] == task["source_observations_sha256"]
            assert digest(dest / "pair.tsv") == task["source_pair_sha256"]
            assert int(summary["added_starts"]) <= sum(int(task[arm + "_requested"]) for arm in batch.ARMS)
            validate_result(row, read(dest / "nesting_receipts.tsv"))
            rows.append(summary)
        missing = sum(row["reason"] == "No sealed recovery receipt" for row in rows)
        verified = sum(row["new_status"] == "verified" for row in rows)
        charge.update(verified=verified, unresolved=len(rows)-verified, missing_receipts=missing,
                      new_optimizer_starts=sum(int(row["added_starts"]) for row in rows),
                      quality_pass=missing == charge["red_task_nonzero_exits"] == 0)
        write(output, rows)
        write(folder / "accounting.tsv", [charge])
        batch.write_seal(seal, [output, folder / "accounting.tsv", folder / "PLAN.sha256",
                                folder / "submission.tsv", folder / "slurm_accounting.tsv"])
        return read(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("manifest", "preflight", "pair", "collect"))
    parser.add_argument("stage", type=int, nargs="?", default=1, choices=(1,))
    args = parser.parse_args()
    if args.mode == "manifest":
        print(f"Verified {len(list(source_rows(args.stage)))} registered frozen pair identities.")
    elif args.mode == "preflight":
        print(f"Froze {len(freeze(args.stage))} original pair recoveries.")
    elif args.mode == "pair":
        run_pair(args.stage)
    else:
        print(f"Collected {len(collect(args.stage))} frozen pair receipts.")

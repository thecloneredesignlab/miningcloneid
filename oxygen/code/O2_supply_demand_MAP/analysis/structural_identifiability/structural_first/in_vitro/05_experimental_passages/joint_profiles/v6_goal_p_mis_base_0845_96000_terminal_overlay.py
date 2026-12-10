"""Recover the full eligible unresolved p_mis_base .845 formal cohort without rank selection."""

import argparse
import csv
import os
from tempfile import TemporaryDirectory
from unittest.mock import patch
from pathlib import Path
import sys

import calibrate_bootstrap as batch
import v6_postv7_runtime as indexed
from bootstrap_pilot import bound_observations
from recover_bootstrap_pairs import Case
from scan import ARCHIVES, digest, read, write
from v6_endpoint_route_recovery import confirm_start_separation, first_reserve
from v6_goal_p_wgd_096_recovery import (FROZEN_PAIR_FILES, LEDGERS, THREADS, confirm_replay,
                                     copy_inputs, replay_endpoint, second_reserve_reason,
                                     test_second_reserve_policy, validate_result, verify_activity)
from v6_goal_p_mis_base_0845_96000 import COORDINATE, NEW, OUT, PARAMETER, PRIOR, slot_line, verify
from v6_pair_array import ArrayRefits, locked
from v6_precision_pairs import bounds, decision
from v6_target_recovery import accounting

FORMAL = OUT / "stages/stage_01"
E_MAXIMUM = 4648
OVERLAY = ARCHIVES / "20261206_v6_goal_p_mis_base_0845_96000_recovery_01"
COLLECTION_FIELDS = ("fresh_total", "fresh_verified", "fresh_unresolved", "fresh_unrun", "fresh_exceedances")


def eligible(row, n=NEW, threshold=E_MAXIMUM):
    assert int(row["fresh_total"]) == n
    verified, unresolved, unrun, k = (int(row["fresh_" + key]) for key in
                                      ("verified", "unresolved", "unrun", "exceedances"))
    assert verified + unresolved + unrun == n and 0 <= k <= verified
    return (row["quality_pass"] == "True" and row["phase"] == "Confirmation" and
            k <= threshold < k + unresolved + unrun)


def deficient_arms(record):
    return [arm for arm in batch.ARMS if int(record[arm + "_qualified_starts"]) < 2]


def source_row(folder, spec, index, disposition):
    """Validate complete immutable sources and use only arm-agreement flags for selection."""
    slot = indexed.read_index(folder / "indexed_seed_manifest.tsv", spec, index)
    bucket, pair = indexed.pair_location(folder, spec, index)
    assert (disposition["replicate"], disposition["seed"]) == (slot["replicate"], slot["seed"])
    seal = pair / "PAIR.sha256"
    if disposition["result"] != "unresolved" or not seal.is_file():
        return dict(task_id=index, replicate=slot["replicate"], seed=slot["seed"],
                    state_sha256=slot["state_sha256"], candidate="False",
                    reason="No recoverable sealed unresolved packet")
    assert digest(seal) == disposition["receipt_sha256"]
    batch.check_seal(seal)
    record = indexed.completed(bucket, pair, spec, slot)
    assert record["status"] == "unresolved"
    batch.pair_receipt(bucket, record)
    assert float(record["fixed_value"]) == float(spec["value"]) and record["parameter"] == PARAMETER
    arms = deficient_arms(record)
    missing = [name for name in FROZEN_PAIR_FILES if not (pair / name).is_file()]
    if missing:
        assert slot["replicate"] == "23678" and missing == ["direction_checks.tsv"]
        return dict(task_id=index, replicate=slot["replicate"], seed=slot["seed"],
                    state_sha256=slot["state_sha256"], candidate="False",
                    reason="Missing archived inputs: " + ", ".join(missing),
                    arms=" ".join(arms), input_seal_sha256=digest(seal),
                    arrays_sha256=record["observations_sha256"], source=str(pair.relative_to(ARCHIVES)),
                    maximum_new_starts=0)
    reason = "Deficient agreement" if arms else "Both arms agree; no arm authorized"
    return dict(task_id=index, replicate=slot["replicate"], seed=slot["seed"],
                state_sha256=slot["state_sha256"], candidate=str(bool(arms)), reason=reason,
                arms=" ".join(arms), input_seal_sha256=digest(seal),
                arrays_sha256=record["observations_sha256"],
                source=str(pair.relative_to(ARCHIVES)),
                maximum_new_starts=2 * len(arms),
                **{arm + "_first_reserve": first_reserve(pair, arm) if arm in arms else ""
                   for arm in batch.ARMS},
                **{f.removesuffix(".tsv") + "_sha256": digest(pair / f) for f in FROZEN_PAIR_FILES})


def inventory():
    batch.check_seal(FORMAL / "COLLECT.sha256")
    assert digest(FORMAL / "COLLECT.sha256") == "959ebb083064d2f35aeb735fc849a534a54eb2d5453f30f4d73c3de2156c995c"
    batch.check_seal(FORMAL / "PLAN.sha256")
    spec = verify(FORMAL)
    result, = read(FORMAL / "anchor_results.tsv")
    assert float(result["coordinate"]) == COORDINATE
    assert int(result["inherited"]) == PRIOR and int(result["pilot_draws_inherited"]) == 0
    assert tuple(int(result["fresh_" + key]) for key in ("exceedances","unresolved","unrun")) == (4528,425,0)
    assert tuple(int(result["pooled_" + key]) for key in ("exceedances","unresolved","unrun")) == (4965,426,0)
    old_counts(result)
    if not eligible(result):
        return []
    rows = []
    disposition = read(FORMAL / "pair_dispositions.tsv")
    assert len(disposition) == NEW
    assert [int(r["task_id"]) for r in disposition] == list(range(1, NEW + 1))
    for index, row in enumerate(disposition, 1):
        if row["result"] in ("unresolved", "unrun"):
            rows.append(source_row(FORMAL, spec, index, row))
        else:
            assert row["result"] == "verified"
    assert len(rows) == int(result["fresh_unresolved"]) + int(result["fresh_unrun"])
    assert len({row["seed"] for row in rows}) == len(rows)
    return rows


def old_counts(raw):
    """Recount the sealed inherited data without scheduling refits of those inputs."""
    entries = {name: sha for sha, name in batch.seal(FORMAL / "PLAN.sha256")}
    source = FORMAL / "prior_pairs.tsv"
    assert digest(source) == entries[source.name]
    records = read(source)
    assert len(records) == PRIOR == 9600
    assert [int(row["replicate"]) for row in records] == list(range(1, PRIOR+1))
    assert len({row["seed"] for row in records}) == PRIOR
    observed = float(raw["observed_statistic"])
    k = sum(row["status"] == "verified" and float(row["statistic"]) >= observed for row in records)
    unknown = sum(row["status"] != "verified" for row in records)
    assert (k, unknown) == (437, 1)
    assert int(raw["pooled_exceedances"]) - int(raw["fresh_exceedances"]) == k
    assert int(raw["pooled_unresolved"]) - int(raw["fresh_unresolved"]) == unknown
    return k, unknown


def normalize(rows):
    fields = tuple(dict.fromkeys(key for row in rows for key in row))
    return [{k: str(r.get(k, "")) for k in fields} for r in rows]


def prepare():
    with locked(OVERLAY / ".prepare.lock"):
        assert not (OVERLAY / "PLAN.sha256").exists(), "Reconcile the existing immutable plan"
        roster = inventory()
        assert roster, "Raw production calibration does not meet the registered rescue gate"
        raw, = read(FORMAL / "anchor_results.tsv")
        candidates = [dict(row, overlay_task_id=i) for i, row in enumerate(
            (r for r in roster if r["candidate"] == "True"), 1)]
        k, u, unrun = (int(raw["fresh_" + key]) for key in ("exceedances", "unresolved", "unrun"))
        required = k + u + unrun - E_MAXIMUM
        assert len(candidates) == 424 and required == 305
        assert sum(r["maximum_new_starts"] for r in candidates) == 874
        proof = OVERLAY / "rank_cap.tsv"
        assert digest(proof) == "060a0fceeb7aee63e53f5080cac1ff14df503674843aa4675c5d23aaa6dd972e"
        bounded = read(proof)
        assert len(bounded) == 425
        assert sum(r["possibly_nonexceeds_if_verified"] == "True" for r in bounded) == 407
        assert sum(r["certainly_exceeds_if_verified"] == "True" for r in bounded) == 17
        for task, rank in zip(roster, bounded):
            assert all(str(task[k]) == rank[k] for k in
                       ("task_id", "seed", "arms", "candidate", "input_seal_sha256", "state_sha256", "arrays_sha256", "maximum_new_starts"))
        excluded, = [r for r in roster if r["candidate"] == "False"]
        assert excluded["replicate"] == "23678" and excluded["maximum_new_starts"] == 0
        assert len(candidates) == len({r["seed"] for r in candidates})
        write(OVERLAY / "candidate_manifest.tsv", candidates)
        write(OVERLAY / "unknown_inventory.tsv", normalize(roster))
        write(OVERLAY / "design_receipt.tsv", [dict(
            raw_collection_sha256=digest(FORMAL / "COLLECT.sha256"),
            raw_plan_sha256=digest(FORMAL / "PLAN.sha256"),
            worker_sha256=digest(Path(__file__)), fresh_total=NEW, pooled_total=NEW + PRIOR,
            fresh_exceedances=k, fresh_unknown=u + unrun, minimum_verified_nonexceedances=required,
            candidates=len(candidates), max_starts=sum(r["maximum_new_starts"] for r in candidates))])
        batch.write_seal(OVERLAY / "PLAN.sha256", [OVERLAY / name for name in
                         ("candidate_manifest.tsv", "unknown_inventory.tsv", "design_receipt.tsv")])


def authorized():
    batch.check_seal(OVERLAY / "EXECUTE.sha256")
    entries = {name for _, name in batch.seal(OVERLAY / "EXECUTE.sha256")}
    evidence = {"release.tsv":"b3d3c03320ea49486d106ef034fd32c658b8d2eb1bacf1456b0f9f1ee9fb26bc",
                "rank_cap.tsv":"060a0fceeb7aee63e53f5080cac1ff14df503674843aa4675c5d23aaa6dd972e"}
    assert {"PLAN.sha256", "execution_approval.tsv", *evidence} <= entries
    assert all(digest(OVERLAY / k) == v for k,v in evidence.items())
    batch.check_seal(OVERLAY / "PLAN.sha256")
    design, = read(OVERLAY / "design_receipt.tsv")
    approval, = read(OVERLAY / "execution_approval.tsv")
    assert approval["approved"] == "True" and approval["worker_sha256"] == design["worker_sha256"]
    assert digest(Path(__file__)) == design["worker_sha256"]
    assert digest(FORMAL / "COLLECT.sha256") == design["raw_collection_sha256"]
    assert digest(FORMAL / "PLAN.sha256") == design["raw_plan_sha256"]
    rows = read(OVERLAY / "candidate_manifest.tsv")
    assert int(approval["max_starts"]) == int(design["max_starts"]) == sum(int(r["maximum_new_starts"]) for r in rows)
    assert len(rows) == int(design["candidates"])
    return rows


def isolated(task, folder, spec, dest, allow_fit=False):
    slot = indexed.read_index(folder / "indexed_seed_manifest.tsv", spec, int(task["task_id"]))
    bucket, source = indexed.pair_location(folder, spec, int(task["task_id"]))
    assert str(source.relative_to(ARCHIVES)) == task["source"]
    old = indexed.completed(bucket, source, spec, slot)
    assert old["status"] == "unresolved"
    stored = {name: (source / name).read_bytes() for name in FROZEN_PAIR_FILES}
    assert {(name, digest(source / name)) for name in stored} == {
        (name, task[name.removesuffix(".tsv") + "_sha256"]) for name in stored}
    assert digest(source / "PAIR.sha256") == task["input_seal_sha256"]
    batch.check_seal(source / "PAIR.sha256")
    copy_inputs(source, dest)
    (dest / "PAIR.sha256").rename(dest / "original_pair_seal.txt")
    assert all((dest / name).read_bytes() == content for name, content in stored.items())
    fit = ArrayRefits(folder / "anchor", PARAMETER)
    fit.out = dest
    fit.new = read(dest / "refit_budget_ledger.tsv")
    assert (dest / "observations.tsv").is_file()
    arrays, generated, checksum = batch.dataset(fit.model, fit.anchor, slot, dest)
    assert generated is None and checksum == task["arrays_sha256"]
    case = Case(dict(slot, value=fit.value), arrays, dest)
    assigned = task["arms"].split()
    before = {name: read(source / name) for name in LEDGERS}
    assert assigned == deficient_arms(old)
    reasons = []
    with bound_observations(fit.model, arrays):
        for entry in before["refit_endpoints.tsv"]:
            replay_endpoint(fit, case, entry)
        original = fit.audit_pair(case)
        assert original["status"] == "unresolved" and deficient_arms(original) == assigned
        result = original
        if allow_fit:
            for arm in assigned:
                arm_baseline = result
                number = int(task[arm + "_first_reserve"])
                fit.dispatch(case, arm, "reserve", number - 1)
                result = fit.audit_pair(case)
                first_id = f"{case.seed}_{arm[0]}_reserve_{number}"
                failed = [r["reason"] for r in read(dest / "start_failures.tsv") if r["attempt"] == first_id]
                failed += [r["solver_message"] for r in read(dest / "refit_endpoints.tsv")
                           if r["attempt"] == first_id and r["solver_message"].startswith("Numerical solver error:")]
                reason = second_reserve_reason(result, arm_baseline, arm, "; ".join(failed))
                if reason:
                    reasons.append(f"{arm}: {reason}")
                    fit.dispatch(case, arm, "reserve", number)
                    result = fit.audit_pair(case)
    dispatched = []
    for name, rows in before.items():
        assert (dest / name).read_bytes().startswith(stored[name])
        new = read(dest / name)[len(rows):]
        assert all(r["arm"] in assigned for r in new)
        for arm in assigned:
            number = int(task[arm + "_first_reserve"])
            allowed = {(arm, f"{case.seed}_{arm[0]}_reserve_{i}") for i in range(number, number + 2)}
            arms_prior = [r for r in rows if r["arm"] == arm]
            added = [r for r in new if r["arm"] == arm]
            verify_activity(arms_prior + added, arms_prior, allowed, "",
                            dispatches=name == "dispatches.tsv")
            if name == "dispatches.tsv":
                confirm_start_separation(fit, case, arms_prior, added, allowed)
                dispatched.extend(added)
    for arm in batch.ARMS:
        if arm not in assigned:
            confirm_replay(result, original, arm)
    assert len(dispatched) <= int(task["maximum_new_starts"])
    validate_result(result, read(dest / "nesting_receipts.tsv"))
    assert all((source / name).read_bytes() == content for name, content in stored.items())
    assert (dest / "observations.tsv").read_bytes() == stored["observations.tsv"]
    return dict(task_id=task["task_id"], replicate=task["replicate"], seed=task["seed"],
                arrays_sha256=checksum, arms=task["arms"], status=result["status"],
                statistic=result["statistic"], reason=result["reason"], added_starts=len(dispatched),
                second_reserve_reason=" | ".join(reasons), observations_generated=False)


def pair():
    assert all(os.environ.get(key) == "1" for key in THREADS)
    tasks = authorized()
    number = int(os.environ["SLURM_ARRAY_TASK_ID"])
    assert 1 <= number <= len(tasks)
    task = tasks[number - 1]
    assert int(task["overlay_task_id"]) == number
    dest = OVERLAY / "pairs" / f"task_{number:05d}"
    with locked(OVERLAY / "locks" / f"{number}.lock"):
        seal = dest / "RECOVERY.sha256"
        if seal.exists():
            batch.check_seal(seal)
            return
        assert not dest.exists(), "Reconcile incomplete prior work; no automatic rerun"
        result = isolated(task, FORMAL, verify(FORMAL), dest, allow_fit=True)
        write(dest / "overlay_result.tsv", [result])
        batch.write_seal(seal, [x for x in dest.iterdir() if x.is_file() and x.suffix in (".tsv", ".txt")])


def collect():
    tasks = authorized()
    with locked(OVERLAY / ".collect.lock"):
        seal = OVERLAY / "COLLECT.sha256"
        if seal.exists():
            batch.check_seal(seal)
            return
        job, = read(OVERLAY / "submission.tsv")
        assert int(job["tasks"]) == len(tasks)
        usage = accounting(OVERLAY, job["array"], len(tasks))
        rows = []
        for task in tasks:
            dest = OVERLAY / "pairs" / f'task_{int(task["overlay_task_id"]):05d}'
            source_seal = dest / "RECOVERY.sha256"
            if not source_seal.exists():
                row = dict(task_id=task["task_id"], replicate=task["replicate"], seed=task["seed"],
                           arms=task["arms"], status="unresolved", statistic="", added_starts="",
                           reason="Missing sealed overlay receipt")
            else:
                batch.check_seal(source_seal)
                row, = read(dest / "overlay_result.tsv")
                assert all(row[k] == task[k] for k in ("task_id", "replicate", "seed", "arrays_sha256", "arms"))
                assert 0 <= int(row["added_starts"]) <= int(task["maximum_new_starts"])
                assert row["observations_generated"] == "False"
            rows.append(row)
        raw, = read(FORMAL / "anchor_results.tsv")
        observed = float(raw["observed_statistic"])
        verified = [r for r in rows if r["status"] == "verified"]
        delta_k = sum(float(r["statistic"]) >= observed for r in verified)
        new_k = int(raw["fresh_exceedances"]) + delta_k
        u = int(raw["fresh_unresolved"]) - len(verified)
        unrun = int(raw["fresh_unrun"])
        missing = sum(row.get("added_starts", "") == "" for row in rows)
        explicit_failures = int(usage["red_task_nonzero_exits"])
        quality_pass = (raw["quality_pass"] == "True"
                        and max(missing, explicit_failures) <= max(4, .01 * len(rows)))
        fresh = bounds(NEW, new_k, u + unrun, .025)
        old_exceeds, old_unknown = old_counts(raw)
        pooled = bounds(NEW + PRIOR, new_k + old_exceeds, u + unrun + old_unknown, .05)
        write(OVERLAY / "overlay_result.tsv", [dict(
            fresh_total=NEW, fresh_exceedances=new_k, fresh_unresolved=u, fresh_unrun=unrun,
            pooled_total=NEW + PRIOR, pooled_exceedances=new_k + old_exceeds, pooled_unresolved=u + old_unknown,
            inherited_total=PRIOR, inherited_exceedances=old_exceeds, inherited_unresolved=old_unknown,
            pooled_unrun=unrun, recovered=len(verified), new_exceedances=delta_k,
            new_nonexceedances=len(verified)-delta_k,
            observed_statistic=observed, raw_quality_pass=raw["quality_pass"],
            overlay_quality_pass=quality_pass, overlay_missing_receipts=missing,
            added_starts=sum(int(row["added_starts"]) for row in rows if row.get("added_starts", "") != ""),
            fresh_decision=decision(fresh), pooled_decision=decision(pooled),
            **{"fresh_" + key: val for key, val in fresh.items()},
            **{"pooled_" + key: val for key, val in pooled.items()})])
        write(OVERLAY / "pair_overlay.tsv", normalize(rows))
        write(OVERLAY / "accounting.tsv", [usage])
        batch.write_seal(seal, [OVERLAY / name for name in ("PLAN.sha256", "EXECUTE.sha256", "submission.tsv",
                         "pair_overlay.tsv", "overlay_result.tsv", "accounting.tsv", "slurm_accounting.tsv")])


def fixture():
    spec = verify(FORMAL)
    result = inventory()
    assert len(result) == 425
    excluded, = [row for row in result if row["candidate"] == "False"]
    assert excluded["replicate"] == "23678" and excluded["maximum_new_starts"] == 0
    result = [row for row in result if row["candidate"] == "True"]
    assert len(result) == 424
    assert [sum(row["arms"] == arm for row in result)
            for arm in ("restricted", "unrestricted", "restricted unrestricted")] == [302, 109, 13]
    with patch.object(indexed, "SEED_BLOCK", 100000):
        try:
            indexed.read_index(FORMAL / "indexed_seed_manifest.tsv", spec, 1)
        except AssertionError:
            pass
        else:
            raise AssertionError("Incompatible seed block passed")
    test_second_reserve_policy()
    assert deficient_arms(dict(restricted_qualified_starts=1, unrestricted_qualified_starts=1)) == [
        "restricted", "unrestricted"]
    try:
        verify_activity([dict(arm="unrestricted", attempt="bad")], [], {("restricted", "good")},
                        "unrestricted", dispatches=True)
    except AssertionError:
        pass
    else:
        raise AssertionError("Wrong-arm fixture passed")
    with (TemporaryDirectory(prefix="v6-pmis0845-formal-overlay-fixture-") as path,
          patch.object(ArrayRefits, "dispatch", side_effect=AssertionError("Fixture called a fit")),
          patch.object(batch, "simulate", side_effect=AssertionError("Fixture generated data"))):
        replayed = [isolated({k: str(v) for k, v in r.items()}, FORMAL, spec,
                             Path(path) / str(r["replicate"])) for r in result]
    assert len(replayed) == 424 and all(r["added_starts"] == 0 and not r["observations_generated"]
                                       and r["status"] == "unresolved" for r in replayed)
    return replayed


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode", choices=("inventory", "fixture", "prepare", "pair", "collect"))
    args = cli.parse_args()
    indexed.SEED_BLOCK = 200000
    indexed.slot_line = slot_line
    if args.mode in ("prepare", "pair", "collect"):
        {"prepare": prepare, "pair": pair, "collect": collect}[args.mode]()
        sys.exit(0)
    rows = inventory() if args.mode == "inventory" else fixture()
    if rows:
        columns = list(dict.fromkeys(key for row in rows for key in row))
        output = csv.DictWriter(sys.stdout, columns, delimiter="\t", lineterminator="\n")
        output.writeheader()
        output.writerows(rows)

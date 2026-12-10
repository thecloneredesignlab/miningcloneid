"""Recover seven frozen mu_hp .26 pairs with native source receipts and bounded starts."""

import argparse
import csv
import os
from tempfile import TemporaryDirectory
from unittest.mock import patch
from pathlib import Path
import sys

import calibrate_bootstrap as batch
from bootstrap_pilot import bound_observations
from recover_bootstrap_pairs import Case
from scan import ARCHIVES, digest, read, write
from v6_endpoint_route_recovery import confirm_start_separation, first_reserve
from v6_goal_p_wgd_096_recovery import (FROZEN_PAIR_FILES, LEDGERS, THREADS, confirm_replay,
                                     copy_inputs, replay_endpoint, second_reserve_reason,
                                     test_second_reserve_policy, validate_result, verify_activity)
from v6_pair_array import ArrayRefits, locked, pair_dir
from v6_remaining_runtime import extended_prior
from v6_precision_pairs import precision
from v6_target_recovery import accounting

PARAMETER = "mu_hp"
VALUE = 0.014497373551085975
T = 1.8353516566271537
NEW = 1599
FORMAL = ARCHIVES / "20261204_v6_targeted_confirmation_01"
LABEL = "a24_mu_hp_upper"
EXTENDED = FORMAL / "anchors" / LABEL
ORIGINAL = ARCHIVES / "20261204_v6_endpoint_confirmation_01/rounds/round_012/anchors/mu_hp_upper_10"
OVERLAY = ARCHIVES / "20261206_v6_goal_mu_hp_026_recovery_01"
EXPECTED_ARMS = {8: ["unrestricted"], 100: ["restricted", "unrestricted"], 155: ["restricted"],
                 445: ["restricted"], 550: ["unrestricted"], 693: ["restricted"], 966: ["unrestricted"]}


def deficient_arms(record):
    return [arm for arm in batch.ARMS if int(record[arm + "_qualified_starts"]) < 2]


def inventory():
    info, = [r for r in read(FORMAL / "precision_audit.tsv") if r["anchor"] == LABEL]
    raw, slots, records = extended_prior(EXTENDED, info, FORMAL, LABEL, PARAMETER)
    assert raw == ORIGINAL and float(info["value"]) == VALUE and float(info["observed_statistic"]) == T
    assert len(slots) == len(records) == NEW
    for key in ("seed", "state_sha256"):
        assert len({slot[key] for slot in slots}) == NEW
    assert {int(r["replicate"]) for r in records if r["status"] != "verified"} == set(EXPECTED_ARMS)
    totals = precision({int(r["replicate"]): r for r in records}, NEW, T, 199)
    assert tuple(totals["pooled_" + k] for k in ("exceedances", "unresolved", "unrun")) == (64, 7, 0)
    assert tuple(totals["fresh_" + k] for k in ("exceedances", "unresolved", "unrun")) == (55, 4, 0)
    rows = []
    for i, (index, expected) in enumerate(sorted(EXPECTED_ARMS.items()), 1):
        anchor = ORIGINAL if index <= 199 else EXTENDED
        slot = slots[index-1]
        pair = pair_dir(anchor, PARAMETER, index)
        record, = read(pair / "pair.tsv")
        batch.pair_receipt(anchor, record)
        assert record == records[index-1] and deficient_arms(record) == expected
        assert batch.state_hash(batch.entropy(slot)) == slot["state_sha256"]
        assert record["seed"] == slot["seed"] and int(record["replicate"]) == index
        if (pair / "PAIR.sha256").is_file():
            batch.check_seal(pair / "PAIR.sha256")
        rows.append(dict(task_id=i, replicate=index, cohort="Original" if index <= 199 else "Earlier confirmation",
                    seed=slot["seed"], state_sha256=slot["state_sha256"], candidate="True",
                    reason="Deficient agreement", arms=" ".join(expected),
                    input_seal_sha256=digest(pair / "pair.tsv"), arrays_sha256=record["observations_sha256"],
                    source=str(pair.relative_to(ARCHIVES)), maximum_new_starts=2*len(expected),
                    **{a+"_first_reserve": first_reserve(pair,a) if a in expected else "" for a in batch.ARMS},
                    **{a+"_old_qualified": int(record[a+"_qualified_starts"]) for a in batch.ARMS},
                    **{f.removesuffix(".tsv")+"_sha256": digest(pair/f) for f in FROZEN_PAIR_FILES}))
    return rows


def normalize(rows):
    fields = tuple(dict.fromkeys(key for row in rows for key in row))
    return [{k: str(r.get(k, "")) for k in fields} for r in rows]


def prepare():
    with locked(OVERLAY / ".prepare.lock"):
        assert not (OVERLAY / "PLAN.sha256").exists(), "Reconcile the existing immutable plan"
        roster = inventory()
        assert roster, "No authenticated frozen cases"
        candidates = [dict(row, overlay_task_id=i) for i, row in enumerate(
            (r for r in roster if r["candidate"] == "True"), 1)]
        k, u, unrun = 64, 7, 0
        assert len(candidates) == 7 and sum(r["maximum_new_starts"] for r in candidates) == 16
        assert len(candidates) == len({r["seed"] for r in candidates})
        write(OVERLAY / "candidate_manifest.tsv", candidates)
        write(OVERLAY / "unknown_inventory.tsv", normalize(roster))
        write(OVERLAY / "design_receipt.tsv", [dict(
            raw_collection_sha256=digest(FORMAL / "FINAL.sha256"),
            raw_plan_sha256=digest(ORIGINAL / "FREEZE.sha256"),
            worker_sha256=digest(Path(__file__)), unchanged_denominator=NEW,
            historical_exceedances=k, historical_unknown=u + unrun, scope="Planning only",
            candidates=len(candidates), max_starts=sum(r["maximum_new_starts"] for r in candidates))])
        batch.write_seal(OVERLAY / "PLAN.sha256", [OVERLAY / name for name in
                         ("candidate_manifest.tsv", "unknown_inventory.tsv", "design_receipt.tsv")])


def authorized():
    batch.check_seal(OVERLAY / "EXECUTE.sha256")
    entries = {name for _, name in batch.seal(OVERLAY / "EXECUTE.sha256")}
    evidence = {"release.tsv": "edea60e6c1e0cad947655f4eca58868e2219157bb5dc7b0231f3fd6c3359de6e"}
    assert {"PLAN.sha256", "execution_approval.tsv", *evidence} <= entries
    assert all(digest(OVERLAY / key) == value for key, value in evidence.items())
    batch.check_seal(OVERLAY / "PLAN.sha256")
    design, = read(OVERLAY / "design_receipt.tsv")
    approval, = read(OVERLAY / "execution_approval.tsv")
    assert approval["approved"] == "True" and approval["worker_sha256"] == design["worker_sha256"]
    assert digest(Path(__file__)) == design["worker_sha256"]
    assert digest(FORMAL / "FINAL.sha256") == design["raw_collection_sha256"]
    assert digest(ORIGINAL / "FREEZE.sha256") == design["raw_plan_sha256"]
    rows = read(OVERLAY / "candidate_manifest.tsv")
    assert int(approval["max_starts"]) == int(design["max_starts"]) == sum(int(r["maximum_new_starts"]) for r in rows)
    assert len(rows) == int(design["candidates"])
    return rows


def isolated(task, dest, allow_fit=False):
    index = int(task["replicate"])
    anchor = ORIGINAL if index <= 199 else EXTENDED
    slot = read(EXTENDED / "seed_manifest.tsv")[index - 1]
    source = pair_dir(anchor, PARAMETER, index)
    assert str(source.relative_to(ARCHIVES)) == task["source"] and task["seed"] == slot["seed"]
    assert task["state_sha256"] == slot["state_sha256"] == batch.state_hash(batch.entropy(slot))
    old, = read(source / "pair.tsv")
    batch.pair_receipt(anchor, old)
    assert old["status"] == "unresolved"
    stored = {name: (source / name).read_bytes() for name in FROZEN_PAIR_FILES}
    assert {(name, digest(source / name)) for name in stored} == {
        (name, task[name.removesuffix(".tsv") + "_sha256"]) for name in stored}
    assert digest(source / "pair.tsv") == task["input_seal_sha256"]
    if (source / "PAIR.sha256").is_file():
        batch.check_seal(source / "PAIR.sha256")
    copy_inputs(source, dest)
    if (dest / "PAIR.sha256").is_file():
        (dest / "PAIR.sha256").rename(dest / "original_pair_seal.txt")
    assert all((dest / name).read_bytes() == content for name, content in stored.items())
    fit = ArrayRefits(anchor, PARAMETER)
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
                needs_second = (int(old[arm+"_qualified_starts"]) == 0 and int(result[arm+"_qualified_starts"]) == 1)
                if needs_second and not reason:
                    reason = "Originally empty deficient arm now has one qualified start; independent agreement required"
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
        result = isolated(task, dest, allow_fit=True)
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
        observed = T
        verified = [r for r in rows if r["status"] == "verified"]
        delta_k = sum(float(r["statistic"]) >= observed for r in verified)
        new_k = 64 + delta_k
        u = 7 - len(verified)
        unrun = 0
        write(OVERLAY / "overlay_result.tsv", [dict(
            historical_total=NEW, historical_exceedances=new_k, historical_unresolved=u, historical_unrun=unrun,
            recovered=len(verified), new_exceedances=delta_k, new_nonexceedances=len(verified)-delta_k,
            starts=sum(int(r["added_starts"]) for r in rows if r["added_starts"]),
            status="Planning only; prior official calibration unchanged")])
        write(OVERLAY / "pair_overlay.tsv", normalize(rows))
        write(OVERLAY / "accounting.tsv", [usage])
        batch.write_seal(seal, [OVERLAY / name for name in ("PLAN.sha256", "EXECUTE.sha256", "submission.tsv",
                         "pair_overlay.tsv", "overlay_result.tsv", "accounting.tsv", "slurm_accounting.tsv")])


def fixture():
    result = inventory()
    assert {r["arms"] for r in result} == {"restricted", "unrestricted", "restricted unrestricted"}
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
    with (TemporaryDirectory(prefix="v6-mu026-overlay-fixture-") as path,
          patch.object(ArrayRefits, "dispatch", side_effect=AssertionError("Fixture called a fit")),
          patch.object(batch, "simulate", side_effect=AssertionError("Fixture generated data"))):
        replayed = [isolated({k: str(v) for k, v in r.items()},
                             Path(path) / str(r["replicate"])) for r in result]
    assert len(replayed) == 7 and all(r["added_starts"] == 0 and not r["observations_generated"]
                                       and r["status"] == "unresolved" for r in replayed)
    return replayed


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode", choices=("inventory", "fixture", "prepare", "pair", "collect"))
    args = cli.parse_args()
    if args.mode in ("prepare", "pair", "collect"):
        {"prepare": prepare, "pair": pair, "collect": collect}[args.mode]()
        sys.exit(0)
    rows = inventory() if args.mode == "inventory" else fixture()
    if rows:
        columns = list(dict.fromkeys(key for row in rows for key in row))
        output = csv.DictWriter(sys.stdout, columns, delimiter="\t", lineterminator="\n")
        output.writeheader()
        output.writerows(rows)

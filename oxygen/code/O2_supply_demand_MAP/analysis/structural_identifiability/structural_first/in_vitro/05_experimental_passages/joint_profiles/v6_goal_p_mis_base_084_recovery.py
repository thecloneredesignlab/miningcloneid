"""Continue only the approved arm of one frozen p_mis_base .84 pair."""

import argparse
import csv
import math
import os
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import calibrate_bootstrap as batch
from bootstrap_pilot import bound_observations
from recover_bootstrap_pairs import AGREE, Case
from scan import ARCHIVES, digest, read, write
from v6_endpoint_route_recovery import confirm_start_separation, first_reserve
from v6_pair_array import ArrayRefits, locked, pair_dir
from v6_seven_recovery import (FROZEN_PAIR_FILES, LEDGERS, copy_inputs, replay_endpoint,
                               validate_result)
from v6_target_recovery import accounting

OUT = ARCHIVES / "20261206_v6_goal_p_mis_base_084_recovery_01"
ORIGINAL = ARCHIVES / "20261204_v6_endpoint_confirmation_01/rounds/round_017/anchors/p_mis_base_lower_01"
PARAMETER = "p_mis_base"
VALUE = 0.0012797784817315644
T = 0.628517632036619
CASES = {
    28: ("8520e2a33c460f22d1b5722196afee11b7b4b46f4593d7470cf9c0a7f120fdc7",
         "73d4409f2cd1a1fe179a8bef8839c242c03312dc63e4b13cceee819c967d3642",
         "95bfe79b9861587af696296b9c6e6a5becfca51bd4924a8e0927661f438f3e6e"),
    83: ("0e8e352e1a3d2e02f981370d20a2a7b141be969f28b667843b21ffd4e4327b3b",
         "136362cb952d25a7b59488ad0821ce0639aec8bbb9f2f9320b0577e9f2439714",
         "4d271dc52d79eea41e680973183567e16bf3499f91db5f8e36d94e3ecf7f8250"),
    90: ("c498db9c736f1c3d78aaac0001d323c945936db820947a6e21ba1561896ce8c7",
         "d463bd814d27d30517b16af845ef6f0f31f2bbac3576d5648bdd7bcf0bdf92ef",
         "ec4980e743a75e70e84e74e3c3a85925cac213b7bf5f8bc713e459b74ae27d47"),
}
THREADS = ("SLURM_CPUS_PER_TASK", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")


def source(index):
    expected, observation_sha, array_sha = CASES[index]
    cohort, arm = "Original", "restricted"
    anchor = ORIGINAL
    slot = read(anchor / "seed_manifest.tsv")[index - 1]
    bucket, path = anchor, pair_dir(anchor, PARAMETER, index)
    assert int(slot["seed"]) == 2030000045001000+index
    assert batch.entropy(slot) == [2030000045,199,1,index]
    assert digest(anchor/"FREEZE.sha256") == "e8177a2ed8a0c0e94ed38ee6ba70acb6bbe0824e3b8b11346ee9900a195bf386"
    assert digest(anchor/"generator_vectors.tsv") == "f9d94894b66b93f685b55a9e630d7cd1d5762103afeb141d44cd4283531627c2"
    assert digest(path/"observations.tsv") == observation_sha
    assert digest(path/"pair.tsv") == expected
    batch.check_seal(anchor / "FREEZE.sha256")
    old, = read(path / "pair.tsv")
    batch.pair_receipt(bucket, old)
    assert (int(slot["replicate"]), old["seed"], old["parameter"], float(old["fixed_value"])) == (
        index, slot["seed"], PARAMETER, VALUE)
    assert old["status"] == "unresolved"
    other = next(a for a in batch.ARMS if a != arm)
    assert int(old[f"{arm}_qualified_starts"]) == 1 and int(old[f"{other}_qualified_starts"]) == 2
    assert batch.state_hash(batch.entropy(slot)) == slot["state_sha256"]
    assert old["observations_sha256"] == array_sha
    selected, = [r for r in read(path/"refit_endpoints.tsv") if r["attempt"]==old["unrestricted_selected"]]
    assert float(old["restricted_floor"])+AGREE-float(selected["loss"])+2e-7 < T
    measured, = read(anchor/"anchors.tsv")
    assert float(measured["fixed_value"]) == VALUE and float(measured["observed_statistic"]) == T
    assert first_reserve(path, arm) == 2
    return anchor, path, slot, old, cohort, arm, other, expected


def manifest(indices):
    assert indices and len(indices) <= 6 and len(set(indices)) == len(indices)
    batch.check_seal(ORIGINAL / "FREEZE.sha256")
    rows = []
    for number, index in enumerate(indices, 1):
        anchor, path, slot, old, cohort, arm, other, expected = source(index)
        receipt, = read(path / "observations_receipt.tsv")
        assert receipt["file_sha256"] == digest(path / "observations.tsv")
        rows.append(dict(task_id=number, replicate=index, cohort=cohort, arm=arm, inactive_arm=other,
                         seed=slot["seed"], state_sha256=slot["state_sha256"], source=str(path.relative_to(ARCHIVES)),
                         source_seal_sha256=expected, anchor_seal_sha256=digest(anchor / "FREEZE.sha256"),
                         observation_sha256=receipt["file_sha256"], arrays_sha256=old["observations_sha256"],
                         first_reserve=first_reserve(path, arm), maximum_starts=2,
                         **{name.removesuffix(".tsv") + "_sha256": digest(path / name)
                            for name in FROZEN_PAIR_FILES}))
    assert len({r["seed"] for r in rows}) == len({r["state_sha256"] for r in rows}) == len(rows)
    return rows


def verify_activity(rows, before, allowed, inactive, *, dispatches=False):
    """Reject altered archived rows and any addition outside the authorized arm."""
    assert rows[:len(before)] == before
    added = rows[len(before):]
    identities = {(row["arm"], row["attempt"]) for row in added}
    assert len(identities) <= 2 and all(arm != inactive for arm, _ in identities)
    assert identities <= allowed
    if dispatches:
        assert len(identities) == len(added)
    return added


def confirm_replay(result, original, inactive):
    for field in ("selected", "floor", "KKT", "qualified_starts"):
        key = f"{inactive}_{field}"
        if key in original:
            assert str(result[key]) == str(original[key]) or (
                field in ("floor", "KKT") and abs(float(result[key]) - float(original[key])) < 1e-9)


def second_reserve_reason(result, original, arm, first_failure):
    """Require corroboration of a materially lower basin or a logged failure."""
    if result["status"] == "verified" or int(result[arm + "_qualified_starts"]) >= 2:
        return ""
    old_floor, new_floor = (float(row[arm + "_floor"]) for row in (original, result))
    if old_floor - new_floor > AGREE:
        return "Materially lower feasible active-arm floor needs independent agreement"
    return first_failure


def test_second_reserve_policy():
    arm = "restricted"
    old = dict(restricted_floor=10.)
    unresolved = dict(status="unresolved", restricted_floor=9.95, restricted_qualified_starts=1)
    assert second_reserve_reason(unresolved, old, arm, "")
    assert not second_reserve_reason(dict(unresolved, restricted_floor=9.99), old, arm, "")
    failure = "No distinct exactly feasible start"
    assert second_reserve_reason(dict(unresolved, restricted_floor=10.), old, arm, failure) == failure
    nesting = dict(unresolved, restricted_qualified_starts=2)
    assert not second_reserve_reason(nesting, old, arm, "")
    assert not second_reserve_reason(dict(unresolved, status="verified"), old, arm, failure)


def run_isolated(task, dest, allow_fit=False):
    index = int(task["replicate"])
    anchor, path, slot, old, cohort, arm, inactive, expected = source(index)
    assert (task["seed"], task["arm"], task["source_seal_sha256"]) == (slot["seed"], arm, expected)
    copy_inputs(path, dest)
    if (dest / "PAIR.sha256").exists():
        (dest / "PAIR.sha256").rename(dest / "original_pair_seal.txt")
    ledgers = {name: read(path / name) for name in LEDGERS}
    for name in FROZEN_PAIR_FILES:
        assert digest(dest / name) == digest(path / name) == task[name.removesuffix(".tsv") + "_sha256"]
    assert (dest / "observations.tsv").is_file()
    fit = ArrayRefits(anchor, PARAMETER)
    fit.out = dest
    fit.new = read(dest / "refit_budget_ledger.tsv")
    arrays, generated, checksum = batch.dataset(fit.model, fit.anchor, slot, dest)
    assert generated is None and checksum == task["arrays_sha256"]
    case = Case(dict(slot, value=fit.value), arrays, dest)
    before = ledgers["dispatches.tsv"]
    first = int(task["first_reserve"])
    assert first == first_reserve(path, arm) and int(task["maximum_starts"]) == 2
    allowed = {(arm, f"{case.seed}_{arm[0]}_reserve_{k}") for k in range(first, first + 2)}
    with bound_observations(fit.model, arrays):
        for entry in ledgers["refit_endpoints.tsv"]:
            replay_endpoint(fit, case, entry)
        original = fit.audit_pair(case)
        assert original["status"] == "unresolved"
        for a in batch.ARMS:
            key = a + "_qualified_starts"
            assert int(original[key]) == int(old[key])
        confirm_replay(original, old, inactive)
        result = original
        second_reason = ""
        if allow_fit:
            fit.dispatch(case, arm, "reserve", first - 1)
            result = fit.audit_pair(case)
            first_id = f"{case.seed}_{arm[0]}_reserve_{first}"
            start_failures = [row["reason"] for row in read(dest / "start_failures.tsv")
                              if row["attempt"] == first_id and row["arm"] == arm]
            solver_failures = [row["solver_message"] for row in read(dest / "refit_endpoints.tsv")
                               if row["attempt"] == first_id and row["arm"] == arm
                               and row["solver_message"].startswith("Numerical solver error:")]
            first_failure = "; ".join(start_failures + solver_failures)
            second_reason = second_reserve_reason(result, original, arm, first_failure)
            if second_reason:
                fit.dispatch(case, arm, "reserve", first)
                result = fit.audit_pair(case)
    added = verify_activity(read(dest / "dispatches.tsv"), before, allowed, inactive, dispatches=True)
    confirm_start_separation(fit, case, before, added, allowed)
    for name in LEDGERS:
        assert (dest / name).read_bytes().startswith((path / name).read_bytes())
        verify_activity(read(dest / name), ledgers[name], allowed, inactive)
    confirm_replay(result, original, inactive)
    validate_result(result, read(dest / "nesting_receipts.tsv"))
    assert digest(dest / "observations.tsv") == task["observation_sha256"]
    assert all(digest(path / name) == task[name.removesuffix(".tsv") + "_sha256"] for name in FROZEN_PAIR_FILES)
    assert result["status"] != "verified" or float(result["statistic"]) < T
    return dict(task_id=task["task_id"], replicate=index, cohort=cohort, arm=arm, seed=slot["seed"],
                state_sha256=slot["state_sha256"], arrays_sha256=checksum, added_starts=len(added),
                status=result["status"], statistic=result["statistic"], reason=result["reason"],
                exceedance=float(result["statistic"]) >= T if result["status"] == "verified" else "",
                inactive_arm_preserved=True, generated_data=False, second_reserve_reason=second_reason)


def fixture(indices):
    from scan import Run
    from v6_precision_followup import audit_observed
    from v6_seven_fresh import preflight
    from v6_sides import SOURCE

    run = Run(SOURCE)
    preflight(run)
    observed = audit_observed(ORIGINAL, run, PARAMETER, VALUE)
    assert float(observed["observed_statistic"]) == T
    test_second_reserve_policy()
    tasks = manifest(indices)
    with (TemporaryDirectory(prefix="v6-pmis084-recovery-test-") as tmp,
          patch.object(ArrayRefits, "dispatch", side_effect=AssertionError("Fixture requested a fit")),
          patch.object(batch, "simulate", side_effect=AssertionError("Fixture requested new data"))):
        rows = [run_isolated(task, Path(tmp) / str(task["replicate"])) for task in tasks]
    assert all(r["added_starts"] == 0 and r["status"] == "unresolved" for r in rows)
    for bad in ({"arm": "restricted", "attempt": "invented"}, {"arm": "unrestricted", "attempt": "wrong_arm"}):
        try:
            verify_activity([bad], [], {("restricted", "approved")}, "unrestricted")
        except AssertionError:
            pass
        else:
            raise AssertionError("Unauthorized dispatch passed")
    return rows


def authorize(base):
    batch.check_seal(base / "EXECUTE.sha256")
    members = {name for _, name in batch.seal(base / "EXECUTE.sha256")}
    assert {"PLAN.sha256", "execution_approval.tsv", "release.tsv"} <= members
    assert digest(base/"release.tsv") == "246f0298ef9a61c923958684f94adfd7955e685fbaf3be8ee7ef85d04fbdf39f"
    batch.check_seal(base / "PLAN.sha256")
    approval, = read(base / "execution_approval.tsv")
    assert approval["approved"] == "True" and approval["worker_sha256"] == digest(Path(__file__))
    tasks = read(base / "task_manifest.tsv")
    assert len(tasks) == 3 and int(approval["maximum_starts"]) == 2 * len(tasks)
    assert tasks == [{k: str(v) for k, v in r.items()} for r in manifest([int(r["replicate"]) for r in tasks])]
    return tasks


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=("fixture", "prepare", "pair", "collect"))
    p.add_argument("--indices", type=int, nargs="+", default=list(CASES))
    args = p.parse_args()
    base = OUT / "recovery" / "stage_01"
    if args.mode == "fixture":
        rows = fixture(args.indices)
        out = csv.DictWriter(sys.stdout, tuple(rows[0]), delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    elif args.mode == "prepare":
        rows = manifest(args.indices)
        with locked(base / ".prepare.lock"):
            assert not (base / "PLAN.sha256").exists()
            write(base / "task_manifest.tsv", rows)
            batch.write_seal(base / "PLAN.sha256", [base / "task_manifest.tsv"])
    elif args.mode == "pair":
        assert all(os.environ.get(key) == "1" for key in THREADS)
        tasks = authorize(base)
        number = int(os.environ["SLURM_ARRAY_TASK_ID"])
        assert 1 <= number <= len(tasks)
        dest = base / "pairs" / f"task_{number:02d}"
        with locked(base / "locks" / f"{number}.lock"):
            seal = dest / "RECOVERY.sha256"
            if seal.exists():
                batch.check_seal(seal)
                return
            assert not dest.exists(), "Reconcile partial work before any repeat"
            write_after = run_isolated(tasks[number - 1], dest, allow_fit=True)
            write(dest / "recovery_result.tsv", [write_after])
            batch.write_seal(seal, [x for x in dest.iterdir() if x.is_file() and x.suffix in (".tsv", ".txt")])
    else:
        tasks = authorize(base)
        with locked(base / ".collect.lock"):
            seal = base / "COLLECT.sha256"
            if seal.exists():
                batch.check_seal(seal)
                return
            job, = read(base / "submission.tsv")
            assert len(tasks) == int(job["tasks"])
            usage = accounting(base, job["array"], len(tasks))
            rows = []
            for task in tasks:
                dest = base / "pairs" / f'task_{int(task["task_id"]):02d}'
                receipt = dest / "RECOVERY.sha256"
                if receipt.exists():
                    batch.check_seal(receipt)
                    row, = read(dest / "recovery_result.tsv")
                    assert all(row[k] == task[k] for k in ("task_id", "replicate", "cohort", "arm", "seed",
                                                          "state_sha256", "arrays_sha256"))
                    assert 0 <= int(row["added_starts"]) <= 2
                    assert row["status"] == "unresolved" or math.isfinite(float(row["statistic"]))
                else:
                    row = dict(task_id=task["task_id"], replicate=task["replicate"], cohort=task["cohort"],
                               arm=task["arm"], seed=task["seed"], state_sha256=task["state_sha256"],
                               arrays_sha256=task["arrays_sha256"], added_starts="", status="unresolved",
                               statistic="", reason="Missing sealed worker receipt", exceedance="",
                               inactive_arm_preserved="", generated_data="", second_reserve_reason="")
                rows.append(row)
            write(base / "recovery_results.tsv", rows)
            write(base / "accounting.tsv", [usage])
            batch.write_seal(seal, [base / name for name in ("PLAN.sha256", "EXECUTE.sha256", "submission.tsv",
                              "recovery_results.tsv", "accounting.tsv", "slurm_accounting.tsv")])


if __name__ == "__main__":
    main()

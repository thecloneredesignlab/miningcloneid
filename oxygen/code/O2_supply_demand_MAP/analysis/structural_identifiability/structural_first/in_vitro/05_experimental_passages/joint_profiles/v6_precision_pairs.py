"""Fit or replay frozen V6 bootstrap pairs and compute failure-inclusive bounds."""

import fcntl
import os
from shutil import copytree

import numpy as np
from scipy.stats import beta

import calibrate_bootstrap as batch
from bootstrap_pilot import bound_observations
from recover_bootstrap_pairs import Case
from scan import apply_fixed, cpu, digest, exact_margins, independent_score, read, write
from v6_pair_array import ArrayRefits, locked, pair_dir


def bounds(total, exceedances, unknown, alpha):
    assert 0 <= exceedances <= exceedances + unknown <= total and total > 0
    high = exceedances + unknown
    return dict(add_one_lower=(1 + exceedances) / (total + 1),
                add_one_upper=(1 + high) / (total + 1),
                cp_lower=float(beta.ppf(alpha / 2, exceedances, total - exceedances + 1))
                if exceedances else 0.,
                cp_upper=float(beta.ppf(1 - alpha / 2, high + 1, total - high))
                if high != total else 1.)


def decision(interval):
    if max(interval["add_one_upper"], interval["cp_upper"]) < .05:
        return "Excluded"
    if min(interval["add_one_lower"], interval["cp_lower"]) > .05:
        return "Retained"
    return "Inconclusive"


def precision(records, total, observed, initial=199):
    """Retain both planned denominators, including failed and unrun pairs."""
    assert 0 <= initial < total and 0 <= observed and np.isfinite(observed)
    assert all(1 <= index <= total for index in records)
    assert all(r["status"] in ("verified", "unresolved") for r in records.values())
    combined = {}
    decisions = []
    for label, cutoff, alpha in (("pooled", 0, .05), ("fresh", initial, .025)):
        rows = [r for i, r in records.items() if i > cutoff]
        good = [float(r["statistic"]) for r in rows if r["status"] == "verified"]
        assert all(np.isfinite(x) and x >= 0 for x in good)
        count = sum(x >= observed for x in good)
        denominator = total - cutoff
        interval = bounds(denominator, count, denominator - len(good), alpha)
        verdict = decision(interval)
        decisions.append(verdict)
        values = dict(total=denominator, verified=len(good), unresolved=len(rows) - len(good),
                      unrun=denominator - len(rows), exceedances=count, confidence=1 - alpha,
                      bernoulli_se_at_cutoff=(.05 * .95 / denominator) ** .5,
                      decision=verdict, **interval)
        combined.update({f"{label}_{key}": value for key, value in values.items()})
    combined["decision"] = decisions[0] if decisions[0] == decisions[1] else "Inconclusive"
    return combined


def recover(anchor, source, destination, index, frozen):
    """Replay a failed archive and allow one new distinct start per affected arm."""
    begin = cpu()
    old, = read(source / "pair.tsv")
    batch.pair_receipt(source.parents[2], old)
    assert (old["status"], old["seed"], int(old["replicate"])) == ("unresolved", frozen["seed"], index)
    original_hash = digest(source / "observations.tsv")
    copytree(source, destination)
    fit = ArrayRefits(anchor, frozen["parameter"])
    fit.out = destination
    fit.new = read(destination / "refit_budget_ledger.tsv")
    arrays, generated, checksum = batch.dataset(fit.model, fit.anchor, frozen, destination)
    assert generated is None and checksum == old["observations_sha256"]
    case = Case(dict(frozen, value=fit.value), arrays, destination)
    original_dispatches = read(destination / "dispatches.tsv")
    with bound_observations(fit.model, arrays):
        for entry in read(destination / "refit_endpoints.tsv"):
            vector = fit.conf.vector(entry)
            fixed = fit.conf.constraints(*case.fit_target(entry["arm"]))
            assert np.array_equal(vector, apply_fixed(vector, fixed)), entry["attempt"]
            parameter = fit.conf.unmap(vector)[0]
            independent_score(fit.model, parameter, entry)
            if entry["outcome"] == "qualified":
                assert min(exact_margins(fit.model, parameter)) >= 0
            fit.rows[case.seed, entry["arm"]].append(entry)
        replay = fit.audit_pair(case)
        assert replay["status"] == old["status"]
        for arm in batch.ARMS:
            assert replay[arm + "_qualified_starts"] == int(old[arm + "_qualified_starts"])
            if replay[arm + "_qualified_starts"] < 2 or (arm == "unrestricted" and not replay["nested"]):
                fit.dispatch(case, arm, "reserve", 1)
            replay = fit.audit_pair(case)
    after = read(destination / "dispatches.tsv")
    assert after[:len(original_dispatches)] == original_dispatches
    added = after[len(original_dispatches):]
    assert len(added) == fit.fits <= 2 and len({r["arm"] for r in added}) == len(added)
    assert all(r["attempt"].endswith("_reserve_2") for r in added)
    assert original_hash == digest(destination / "observations.tsv")
    if replay["status"] == "verified":
        assert replay["nested"] and replay["independent_likelihood_error"] < 2e-7
        nesting = read(destination / "nesting_receipts.tsv")
        assert len(nesting) == 2
        assert all(float(r["absolute_score_error"]) <= 1e-7 and
                   float(r["maximum_prediction_error"]) <= 1e-10 and
                   float(r["maximum_margin_error"]) <= 1e-12 for r in nesting)
    result = dict(old)
    result.update(replay)
    write(destination / "recovery_pair.tsv", [result])
    return dict(parameter=frozen["parameter"], value=fit.value, replicate=index, seed=frozen["seed"],
                observations_sha256=checksum, file_sha256=original_hash, old_status=old["status"],
                new_status=replay["status"], statistic=replay["statistic"], reason=replay["reason"],
                added_starts=len(added), new_cpu_seconds=cpu() - begin)


def admit(ledger, task, state=None):
    """Count distinct failed slots across both looks before admitting a new pair."""
    path = ledger / "admission.tsv"
    index = int(task["replicate"])
    with locked(ledger / ".admission.lock"):
        rows = {int(r["replicate"]): r for r in read(path)}
        if state is None:
            if index in rows:
                assert rows[index]["seed"] == task["seed"]
                return rows[index]["state"]
            prior, = read(ledger / "prior_failure_count.tsv")
            failures = int(prior["failed"]) + sum(r["state"] in ("unresolved", "technical_failure") for r in rows.values())
            limit = 40 if int(task["total"]) == 799 else 80
            state = "stopped_before_fit" if failures >= limit else "admitted"
            rows[index] = dict(replicate=index, seed=task["seed"],
                               array_job=os.getenv("SLURM_ARRAY_JOB_ID", ""),
                               array_task=os.getenv("SLURM_ARRAY_TASK_ID", ""),
                               failures_at_admission=failures, state=state)
        else:
            assert rows[index]["state"] == "admitted"
            rows[index]["state"] = state
        write(path, [rows[i] for i in sorted(rows)])
        return state


def execute(anchor, task):
    """Use the unchanged six-start numerical contract for a new draw."""
    start = cpu()
    index = int(task["replicate"])
    assert os.getenv("SLURM_CPUS_PER_TASK") == "1"
    assert all(os.getenv(key) == "1" for key in
               ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"))
    assert digest(anchor / "FREEZE.sha256") == task["seal_sha256"]
    batch.check_seal(anchor / "FREEZE.sha256")
    name = task["parameter"]
    seed = read(anchor / "seed_manifest.tsv")[index - 1]
    assert (seed["parameter"], seed["seed"], int(seed["replicate"])) == (name, task["seed"], index)
    place = pair_dir(anchor, name, index)
    with locked(anchor / "locks" / f"{index:03d}.lock", fcntl.LOCK_EX | fcntl.LOCK_NB):
        existing = read(place / "pair.tsv")
        if existing:
            result, = existing
            batch.pair_receipt(anchor, result)
            assert result["seed"] == seed["seed"]
            return
        state = admit(anchor, task)
        if state == "stopped_before_fit":
            return
        assert state == "admitted"
        place.mkdir(parents=True, exist_ok=True)
        try:
            fit = ArrayRefits(anchor, name)
            observed, = read(anchor / "anchors.tsv")
            assert fit.value == float(observed["fixed_value"])
            fit.pair(seed, place)
            result, = read(place / "pair.tsv")
            batch.pair_receipt(anchor, result)
            write(place / "execution.tsv", [dict(seed=seed["seed"], status=result["status"],
                                                new_cpu_seconds=cpu() - start)])
            admit(anchor, task, result["status"])
        except Exception:
            admit(anchor, task, "technical_failure")
            raise

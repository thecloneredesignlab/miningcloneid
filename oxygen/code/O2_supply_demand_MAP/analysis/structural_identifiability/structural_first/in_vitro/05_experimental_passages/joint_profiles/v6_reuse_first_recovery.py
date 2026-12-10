"""Recover the frozen restricted arm of V6 p_mis_base replicate 1488 once."""

import argparse
import os
from pathlib import Path
import resource
import signal
from tempfile import TemporaryDirectory

import numpy as np

import calibrate_bootstrap as batch
from bootstrap_pilot import bound_observations
from recover_bootstrap_pairs import BudgetEnd, Case, active_distance
from scan import ARCHIVES, MATERIAL_SEPARATION, apply_fixed, cpu, digest, exact_margins, independent_score, read, write
from v6_endpoint_hard_repair import PARAMETER, SAMPLE_HASH, SEED, VALUE
from v6_pair_array import locked, pair_dir
from v6_seven_recovery import LEDGERS, copy_inputs, replay_endpoint, validate_result
from v6_v7_reference_hard_repair import ReferenceHardCaseRefits

OUT = ARCHIVES / "20261205_v6_reuse_first_01" / "recovery"
ANCHOR_LABEL = "a81_p_mis_base_lower"
ANCHOR = ARCHIVES / "20261204_v6_remaining_confirmation_01" / "anchors" / ANCHOR_LABEL
PAIR_ROOT = Path("recovery/stage_01") / ANCHOR_LABEL
SOURCE = pair_dir(ARCHIVES / "20261205_v6_v7_reference_01" / PAIR_ROOT, PARAMETER, 1488)
START_ROOT = ARCHIVES / "20261205_v6_seven_confirmation_01" / PAIR_ROOT
ANCHOR_SHA = "8a1041cd2484ec4106dbe524ef5b5468d21acf0f7850542c6fa702ecc3b82f77"
SOURCE_SHA = "2e8addb2daea568e46dabe2ea3e1f6f9f3960b84a3aa7e35871a1b823022e37a"
OBS_FILE_SHA = "43363052a045733ca82396145c4295d2ddc3fc06e576c088e4f2fb400f45f68b"
START_SOURCES = (
    (545, "d11defb5a06eed0654acc5bcc77de1e8fbab98c3ada8e5bdaa21dded56c3e1bb"),
    (789, "2fe37271cc0f945407bbf69664a61aa8bfca390dd5c360a9188051846353fefc"),
)
CPU_CAP = 1440
SEAL_RESERVE = 30


def verified_seal(path, checksum):
    assert digest(path) == checksum
    batch.check_seal(path)


def original_inputs():
    verified_seal(ANCHOR / "FREEZE.sha256", ANCHOR_SHA)
    verified_seal(SOURCE / "V7_RECOVERY.sha256", SOURCE_SHA)
    assert digest(SOURCE / "observations.tsv") == OBS_FILE_SHA
    old, = read(SOURCE / "v7_pair.tsv")
    slot = read(ANCHOR / "seed_manifest.tsv")[1487]
    obs, = read(ANCHOR / "anchors.tsv")
    assert (int(slot["seed"]), int(slot["replicate"]), slot["parameter"]) == (SEED, 1488, PARAMETER)
    assert float(obs["fixed_value"]) == VALUE and float(obs["observed_statistic"]) == .6721331080493655
    assert old["observations_sha256"] == SAMPLE_HASH and old["seed"] == slot["seed"]
    assert (old["status"], old["reason"], old["nested"]) == ("unresolved", "restricted agreement", "True")
    assert (old["restricted_qualified_starts"], old["unrestricted_qualified_starts"]) == ("1", "2")
    return old, slot


class FrozenRefits(ReferenceHardCaseRefits):
    def __init__(self, slot, original):
        super().__init__(ANCHOR, slot, original)
        self.plan = {}

    def _check_dispatch(self, case, arm, kind, step):
        assert self.passed and (case.seed, case.target, case.value) == (SEED, PARAMETER, VALUE)
        assert arm == "restricted" and kind == "reserve" and step in (8, 9)

    def candidates(self, case, arm, kind, step):
        self._check_dispatch(case, arm, kind, step)
        label, x = self.plan[step]
        if self.current_start is not None:
            assert self.current_start[0] == label and np.array_equal(self.current_start[1], x)
        return label, x.copy()


def start_receipts(fit):
    conf = fit.conf
    fixed = conf.constraints(PARAMETER, VALUE)
    r5 = conf.vector(fit.original[f"{SEED}_r_reserve_5"])
    previous = [fit.run.start(row) for row in read(SOURCE / "dispatches.tsv") if row["arm"] == "restricted"]
    mechanism = [i for i in range(len(conf.targets)) if i not in fixed]
    rows = []
    for i, (replicate, expected) in enumerate(START_SOURCES):
        source = pair_dir(START_ROOT, PARAMETER, replicate)
        verified_seal(source / "RECEIPT.sha256", expected)
        selected, = read(source / "recovery_pair.tsv")
        attempt = selected["restricted_selected"]
        assert selected["status"] == "verified" and selected["parameter"] == PARAMETER
        assert attempt == selected["seed"] + "_r_main_2" and float(selected["fixed_value"]) == VALUE
        ref, = [r for r in read(source / "refit_endpoints.tsv") if r["attempt"] == attempt]
        assert ref["outcome"] == "qualified" and ref["arm"] == "restricted"
        x = apply_fixed((7 * r5 + conf.vector(ref)) / 8., fixed)
        assert np.all((0 <= x) & (x <= 1))
        p = conf.unmap(x)[0]
        margins = exact_margins(fit.model, p)
        assert len(margins) == 110 and min(margins) > .01
        dist = min(active_distance(conf, x, v, fixed) for v in previous)
        mdist = min(float(np.linalg.norm((x-v)[mechanism])) for v in previous)
        assert min(dist, mdist) > MATERIAL_SEPARATION
        label = f"Seven eighths frozen restricted R5 plus one eighth restricted endpoint {attempt}"
        fit.plan[8+i] = label, x
        rows.append(dict(seed=SEED, restricted_reserve=9+i, source=str(source.relative_to(ARCHIVES)),
                         source_receipt_sha256=expected, source_attempt=attempt, start_label=label,
                         minimum_donor_margin=min(margins), donor_8=margins[8], donor_49=margins[49],
                         minimum_active_distance=dist, minimum_mechanism_distance=mdist,
                         frozen_sample_loss=independent_score(fit.model, p)["loss"],
                         **{f"x_{key}": float(v) for key, v in zip(conf.names, x)}))
        previous.append(x)
    return rows


def prepare(dest, old, slot):
    copy_inputs(SOURCE, dest)
    assert digest(dest / "observations.tsv") == OBS_FILE_SHA
    original = read(SOURCE / "refit_endpoints.tsv")
    fit = FrozenRefits(slot, original)
    fit.out = dest
    fit.new = read(dest / "refit_budget_ledger.tsv")
    arrays, generated, checksum = batch.dataset(fit.model, fit.anchor, slot, dest)
    assert generated is None and checksum == SAMPLE_HASH
    case = Case(dict(slot, value=VALUE), arrays, dest)
    with bound_observations(fit.model, arrays):
        for row in original:
            replay_endpoint(fit, case, row)
        replay = fit.audit_pair(case)
        assert replay["reason"] == old["reason"] and replay["nested"]
        assert (replay["restricted_qualified_starts"], replay["unrestricted_qualified_starts"]) == (1, 2)
        assert fit.preflight_gate(case)
        for i in (7, 8):
            row = fit.original[f"{SEED}_r_reserve_{i}"]
            x = fit.conf.vector(row)
            fixed = fit.conf.constraints(PARAMETER, VALUE)
            checked, _ = fit.run.accept(x, fit.run.start(row), fixed, PARAMETER, VALUE, row["attempt"],
                                        row["source"], "audit", {}, saved=row)
            assert checked["outcome"] == row["outcome"] == "provisional"
            assert abs(float(row["stationarity"])-checked["stationarity"]) < .001
        starts = start_receipts(fit)
    return fit, case, arrays, starts


def plan_row():
    return dict(seed=SEED, authorized_arm="restricted", max_starts=2, max_cpu_seconds=CPU_CAP,
                source_sha256=SOURCE_SHA, observations_sha256=SAMPLE_HASH,
                observations_file_sha256=OBS_FILE_SHA, worker_sha256=digest(Path(__file__)))


def freeze(folder):
    with locked(folder / ".freeze.lock"):
        if (folder / "PLAN.sha256").is_file():
            batch.check_seal(folder / "PLAN.sha256")
            assert read(folder / "plan.tsv") == [{k: str(v) for k, v in plan_row().items()}]
            return
        old, slot = original_inputs()
        with TemporaryDirectory() as tmp:
            dest = Path(tmp) / "pair"
            _, _, _, starts = prepare(dest, old, slot)
            write(folder / "controls.tsv", read(dest / "reference_hard_case_gate.tsv"))
        write(folder / "starts.tsv", starts)
        write(folder / "plan.tsv", [plan_row()])
        batch.write_seal(folder / "PLAN.sha256", [folder / name for name in ("controls.tsv", "starts.tsv", "plan.tsv")])


def authorize(folder):
    batch.check_seal(folder / "EXECUTE.sha256")
    verified = {name: sha for sha, name in batch.seal(folder / "EXECUTE.sha256")}
    for name in ("PLAN.sha256", "execution_approval.tsv"):
        assert digest(folder / name) == verified[name]
    batch.check_seal(folder / "PLAN.sha256")
    assert read(folder / "plan.tsv") == [{k: str(v) for k, v in plan_row().items()}]
    approval, = read(folder / "execution_approval.tsv")
    assert approval["approved"] == "True" and int(approval["max_cpu_seconds"]) == CPU_CAP
    assert int(approval["max_starts"]) == 2 and approval["worker_sha256"] == digest(Path(__file__))


def install_cap():
    soft, hard = resource.getrlimit(resource.RLIMIT_CPU)
    maximum = CPU_CAP if hard == resource.RLIM_INFINITY else min(hard, CPU_CAP)
    warning = maximum-SEAL_RESERVE if soft == resource.RLIM_INFINITY else min(soft, maximum-SEAL_RESERVE)
    assert cpu() < warning
    def hit(signum, frame):
        # Keep the hard aggregate ceiling while allowing the final receipt to be sealed.
        resource.setrlimit(resource.RLIMIT_CPU, (maximum, maximum))
        raise BudgetEnd("Frozen-pair CPU allocation reached")
    signal.signal(signal.SIGXCPU, hit)
    resource.setrlimit(resource.RLIMIT_CPU, (warning, maximum))
    return warning


def execute_pair():
    fields = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS",
              "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")
    assert all(os.environ.get(name) == "1" for name in fields)
    assert os.environ["SLURM_CPUS_PER_TASK"] == "1" and os.environ["SLURM_JOB_ID"]
    if "SLURM_ARRAY_TASK_ID" in os.environ:
        assert os.environ["SLURM_ARRAY_TASK_ID"] == "1"
    limit = install_cap()
    authorize(OUT)
    dest = OUT / "replicate_1488"
    with locked(OUT / ".pair.lock"):
        if (dest / "RECOVERY.sha256").is_file():
            batch.check_seal(dest / "RECOVERY.sha256")
            return read(dest / "reuse_pair.tsv")[0]
        if dest.exists() or (OUT / "execution_started.tsv").exists():
            raise RuntimeError("An incomplete recovery already exists; the one-pass allocation is closed")
        write(OUT / "execution_started.tsv", [dict(seed=SEED, slurm_job=os.environ["SLURM_JOB_ID"],
                                                   max_starts=2, max_cpu_seconds=CPU_CAP)])
        old, slot = original_inputs()
        fit, case, arrays, starts = prepare(dest, old, slot)
        # The previous seal applies to the untouched source, not to the new continuation ledgers.
        (dest / "V7_RECOVERY.sha256").rename(dest / "v7_source_seal.txt")
        fit.deadline = limit
        planned = read(OUT / "starts.tsv")
        assert len(planned) == len(starts) == 2
        for a, b in zip(starts, planned):
            assert a.keys() == b.keys()
            for key in a:
                if key.startswith("x_") or not isinstance(a[key], (float, np.floating)):
                    assert str(a[key]) == b[key], key
                else:
                    assert abs(a[key]-float(b[key])) <= 2e-7, key
        before = {name: read(SOURCE / name) for name in LEDGERS}
        held = ""
        with bound_observations(fit.model, arrays):
            pair = fit.audit_pair(case)
            for step in (8, 9):
                if not pair["nested"] or pair["restricted_qualified_starts"] >= 2:
                    break
                try:
                    fit.dispatch(case, "restricted", "reserve", step)
                except BudgetEnd as error:
                    held = str(error)
                    break
                pair = fit.audit_pair(case)
            pair = fit.audit_pair(case)
        for name, prefix in before.items():
            rows = read(dest / name)
            assert rows[:len(prefix)] == prefix
            assert all(r["arm"] == "restricted" for r in rows[len(prefix):])
        new = read(dest / "dispatches.tsv")[len(before["dispatches.tsv"]):]
        assert len(new) <= 2
        for i, r in enumerate(new):
            assert r["attempt"] == f"{SEED}_r_reserve_{9+i}" and r["arm"] == "restricted"
            assert np.array_equal(fit.run.start(r), fit.plan[8+i][1])
        assert pair["unrestricted_qualified_starts"] == 2 and pair["unrestricted_selected"] == old["unrestricted_selected"]
        assert float(pair["unrestricted_floor"]) == float(old["unrestricted_floor"])
        validate_result(pair, read(dest / "nesting_receipts.tsv"))
        if pair["status"] == "verified":
            assert 0. <= pair["statistic"] <= .0208884 and not held
        assert digest(dest / "observations.tsv") == OBS_FILE_SHA
        write(dest / "reuse_pair.tsv", [dict(old, **pair)])
        write(dest / "reuse_accounting.tsv", [dict(seed=SEED, slurm_job=os.environ["SLURM_JOB_ID"],
              restricted_attempts_started=len(new), restricted_attempts_finished=fit.fits if not held else
              len(read(dest / "refit_endpoints.tsv"))-len(before["refit_endpoints.tsv"]), unrestricted_attempts=0,
              observed_statistic=.6721331080493655, observation_file_sha256=OBS_FILE_SHA,
              source_seal_sha256=SOURCE_SHA, plan_sha256=digest(OUT / "PLAN.sha256"),
              cpu_seconds_before_sealing=cpu(), max_cpu_seconds=CPU_CAP, cpu_stop=held)])
        batch.write_seal(dest / "RECOVERY.sha256", [p for p in dest.iterdir() if p.suffix in (".tsv", ".txt")])
        batch.check_seal(dest / "RECOVERY.sha256")
        return pair


def run_pair():
    try:
        return execute_pair()
    except BudgetEnd as error:
        # The soft warning may also interrupt a preflight or audit between dispatches.
        # In that case preserve the last independently sealed classification and all
        # partial records. A new pair job may never resume this one-pass allocation.
        marker, = read(OUT / "execution_started.tsv")
        assert marker["slurm_job"] == os.environ["SLURM_JOB_ID"]
        dest = OUT / "replicate_1488"
        with locked(OUT / ".pair.lock"):
            old, = read(SOURCE / "v7_pair.tsv")
            assert old["status"] == "unresolved" and old["statistic"] == ""
            dest.mkdir(parents=True, exist_ok=True)
            nprior = len(read(SOURCE / "dispatches.tsv"))
            rows = read(dest / "dispatches.tsv")[nprior:]
            assert [r["attempt"] for r in rows] == [f"{SEED}_r_reserve_{9+i}" for i in range(len(rows))]
            assert len(rows) <= 2 and all(r["arm"] == "restricted" for r in rows)
            if (dest / "observations.tsv").exists():
                assert digest(dest / "observations.tsv") == OBS_FILE_SHA
            write(dest / "reuse_pair.tsv", [old])
            write(dest / "reuse_accounting.tsv", [dict(seed=SEED, slurm_job=marker["slurm_job"],
                  restricted_attempts_started=len(rows), unrestricted_attempts=0, source_seal_sha256=SOURCE_SHA,
                  max_cpu_seconds=CPU_CAP, cpu_seconds_before_sealing=cpu(), cpu_stop=str(error))])
            batch.write_seal(dest / "RECOVERY.sha256", [p for p in dest.iterdir() if p.suffix in (".tsv", ".txt")])
            batch.check_seal(dest / "RECOVERY.sha256")
            return old


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("preflight", "freeze", "pair"))
    args = parser.parse_args()
    if args.mode == "pair":
        print(run_pair(), flush=True)
    elif args.mode == "freeze":
        freeze(OUT)
    else:
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            freeze(folder)
            print(f"Replayed {len(read(folder/'controls.tsv'))} controls and froze two candidate vectors. No fit.")

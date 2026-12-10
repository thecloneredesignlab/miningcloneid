"""Fit the released p_mis_base observed-only anchors using the frozen V6 baseline."""

import argparse
from hashlib import sha256
from math import inf
import os
from pathlib import Path
import resource
import signal

import numpy as np

import calibrate_bootstrap as batch
from bootstrap_pilot import verify_likelihood_scale
from recover_bootstrap_pairs import BudgetEnd, active_distance, review_arm
from scan import (ARCHIVES, MATERIAL_SEPARATION, Run, apply_fixed, choose_start, cpu, digest,
                  exact_margins, independent_score, known, read, write)
from v6_anchor_rotation_runtime import support
from v6_pair_array import locked
from v6_precision_followup import STATIC_FILES, audit_observed, utc
from v6_seven_fresh import preflight as production_preflight
from v6_sides import SOURCE, registered_value
from v6_target_recovery import accounting


OUT = ARCHIVES / "20261206_v6_goal_p_mis_base_08775_observed_01"
REGISTER = ARCHIVES / "20261205_v6_anchor_rotation_01"
CANDIDATES = {
    1: ("p_mis_base", .8775, .875, .885),
}
RELEASE_SHA = "a91cb8600d701785b514a59901c605a20383f3a5994c6e4aea2189b1a922230d"
START_CAP = 4
CPU_CAP = 4 * 60 * 60
CPU_RESERVE = 15
THREADS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")


def observed_root(directory=OUT):
    return Path(directory) / "observed"


def candidate_dir(slot, directory=OUT):
    name, _, _, _ = CANDIDATES[slot]
    return observed_root(directory) / f"{slot:02d}_{name}"


def prior_hold():
    prior = ARCHIVES / "20261206_v6_goal_p_mis_base_0875_R_second_screen_recovery_01"
    seal = prior / "COLLECT.sha256"
    batch.check_seal(seal)
    assert digest(seal) == "99d6d670fe7766d60c3d7d140d52f914d5f76185fae969b341cb32ec9558dfba"
    result, = read(prior / "overlay_result.tsv")
    n,k,u,f = (int(result["fresh_" + field]) for field in ("total","exceedances","unresolved","unrun"))
    assert (n,k,u,f) == (3199,176,1,0) and k+u < 178
    return digest(seal)


def registered_sources():
    batch.check_seal(REGISTER / "FINAL.sha256")
    rows = read(REGISTER / "tested_values.tsv")
    controls = (
        ("0855_0875_observed", "02", .875, "41c0ba020417e3da89f3b996b7111b3b87160d00d4a83727702c38e87cd33302"),
        ("0885_observed", "01", .885, "5c2eb2ecf9bd5ce21d91074b182dbad84f55b92ac1e793104d016a9c553cb909"),
    )
    for name, slot, coordinate, expected in controls:
        source = ARCHIVES / f"20261206_v6_goal_p_mis_base_{name}_01/observed"
        batch.check_seal(source / "COLLECT.sha256")
        assert digest(source / "COLLECT.sha256") == expected
        packet = source / f"{slot}_p_mis_base"
        batch.check_seal(packet / "COMPLETE.sha256")
        batch.check_seal(packet / "FREEZE.sha256")
        status, = read(packet / "observed_status.tsv")
        assert status["status"] == "Verified" and int(status["qualifying_starts"]) >= 2
        assert float(status["coordinate"]) == coordinate
        rows.append(dict(status, packet=str(packet.relative_to(ARCHIVES))))
    return rows


def resolve_flank(point):
    """Resolve an archived calibration wrapper back to its measured V6 fit."""
    registered = ARCHIVES / point["packet"]
    source = registered
    first = True
    seen = set()
    while True:
        assert source not in seen
        seen.add(source)
        seal = source / "FREEZE.sha256"
        entries = {name: sha for sha, name in batch.seal(seal)}
        if "observed/attempts.tsv" in entries:
            break
        wrapper = source.parents[1]
        table = wrapper / "precision_audit.tsv"
        sealed = {name: sha for sha, name in batch.seal(wrapper / "FINAL.sha256")}
        assert digest(table) == sealed[table.name]
        row, = [entry for entry in read(table) if entry["anchor"] == source.name]
        assert row["input_sha256"] == digest(seal)
        next_source = ARCHIVES / row["packet"]
        next_seal = next_source / "FREEZE.sha256"
        assert row["source_sha256"] == digest(next_seal)
        next_entries = {name: sha for sha, name in batch.seal(next_seal)}
        assert all(entries[file] == next_entries[file] for file in STATIC_FILES)
        if first:
            assert row["parameter"] == point["parameter"] and float(row["value"]) == float(point["value"])
            first = False
        source = next_source
    return registered, source


def manifest():
    """Read only frozen registries and confirm all candidate coordinates are unused."""
    points = registered_sources()
    prior_hold()
    for archive in ARCHIVES.glob("*_v6_*"):
        if archive == OUT:
            continue
        candidates = (archive/"tested_values.tsv", archive/"observed_results.tsv",
                      *archive.glob("observed/*/observed_status.tsv"))
        for path in candidates:
            for row in read(path):
                coord = row.get("coordinate") or row.get("normalized_coordinate")
                if row.get("parameter")=="p_mis_base" and coord and any(abs(float(coord)-x)<1e-12 for x in (.8775,)):
                    raise RuntimeError(f"Existing exact coordinate found; audit for reuse: {path}")
    rows = []
    for slot, (name, x, left, right) in CANDIDATES.items():
        assert not any(r["parameter"] == name and abs(float(r["coordinate"])-x) < 1e-12 for r in points)
        for flank, coordinate in (("Lower", left), ("Upper", right)):
            point, = [r for r in points if r["parameter"] == name and abs(float(r["coordinate"])-coordinate) < 1e-12]
            registration, raw = resolve_flank(point)
            rows.append(dict(slot=slot, parameter=name, coordinate=x, flank=flank, flank_coordinate=coordinate,
                             flank_value=point["value"], registration=str(registration.relative_to(ARCHIVES)),
                             raw_packet=str(raw.relative_to(ARCHIVES)),
                             registration_sha256=digest(registration / "FREEZE.sha256"),
                             observed_sha256=digest(raw / "FREEZE.sha256")))
    return rows


def attempt_id(slot, number):
    return f"v6_pmis_geometry_{slot:02d}_{number}"


def preflight(run=None):
    """Replay native archived controls and register four starts per target. Zero fits."""
    run = run or Run(SOURCE)
    production_preflight(run)
    source_rows = manifest()
    controls, recipes = [], []
    base = run.baseline_x()
    baseline = run.conf.unmap(base)[0]
    base_score = independent_score(run.model, baseline)["loss"]
    for slot, (name, coordinate, _, _) in CANDIDATES.items():
        value = registered_value(run.conf, base, name, coordinate)
        assert abs(run.conf.target_coordinate(name,value)-coordinate) < 1e-12
        fixed = run.conf.constraints(name,value)
        directions = []
        for row in source_rows:
            if row["slot"] != slot:
                continue
            source = ARCHIVES / row["raw_packet"]
            registration = ARCHIVES / row["registration"]
            assert digest(source/"FREEZE.sha256") == row["observed_sha256"]
            assert digest(registration/"FREEZE.sha256") == row["registration_sha256"]
            replay = audit_observed(source,run,name,float(row["flank_value"]))
            vector, = read(source/"generator_vectors.tsv")
            x = apply_fixed(run.conf.vector(vector),fixed)
            directions.append((f'{row["flank"]} archived flank',x))
            controls.append(dict(row, value=value, archived_starts=replay["starts"],
                                 archived_statistic=replay["observed_statistic"],
                                 projected_minimum_donor_margin=float(min(exact_margins(run.model,run.conf.unmap(x)[0]))),
                                 projected_native_support=support(run,x), frozen_baseline_J=base_score,
                                 status="Verified", timestamp_utc=utc()))
        low, high = directions
        projected = ("Projected unrestricted joint fit",apply_fixed(base,fixed))
        alternatives = known(run.conf)
        # Keep each required origin. If the projected vector is infeasible,
        # repair that vector with the certified donor-feasible start constructor.
        banks = ([low], [high], [projected], alternatives)
        starts = []
        for number, preferred in enumerate(banks,1):
            label = attempt_id(slot,number)
            salt = int.from_bytes(sha256(label.encode()).digest()[:4],"little")
            chosen = choose_start(run.model,run.conf,fixed,preferred,starts,inf,salt)
            assert chosen is not None, (slot, number)
            origin,x,_ = chosen
            minimum = float(min(exact_margins(run.model,run.conf.unmap(x)[0])))
            nearest = min((active_distance(run.conf,x,y,fixed) for y in starts),default=None)
            assert minimum >= 0. and (nearest is None or nearest > MATERIAL_SEPARATION)
            score = independent_score(run.model,run.conf.unmap(x)[0])["loss"]
            recipes.append(dict(slot=slot, attempt=label, planned_index=number, parameter=name,
                                coordinate=coordinate, fixed_value=value, source=origin,
                                independent_score=score, minimum_donor_margin=minimum,
                                minimum_start_separation=nearest if nearest is not None else "",
                                native_support=support(run,x),
                                **{f"x_{key}": float(v) for key,v in zip(run.conf.names,x)}))
            starts.append(x)
    assert len(recipes) == len({r["attempt"] for r in recipes}) == len(CANDIDATES)*START_CAP
    return controls,recipes


def freeze(directory=OUT):
    """Seal the read-only measured-data preflight and CPU ceiling."""
    observed = observed_root(directory)
    with locked(observed/".freeze.lock"):
        ready = observed/"PLAN.sha256"
        if ready.is_file():
            batch.check_seal(ready)
            return
        controls, recipes = preflight()
        write(observed/"flank_replay.tsv",controls)
        write(observed/"start_plan.tsv",recipes)
        write(observed/"plan.tsv",[dict(anchors=len(CANDIDATES), starts_per_anchor=START_CAP,total_start_cap=len(CANDIDATES)*START_CAP,
              max_cpu_seconds_per_anchor=CPU_CAP,max_cpu_seconds=len(CANDIDATES)*CPU_CAP,sha256=digest(Path(__file__)),
              predecessor_sha256=prior_hold(),
              timestamp_utc=utc())])
        batch.write_seal(ready,[observed/f for f in ("flank_replay.tsv","start_plan.tsv","plan.tsv")])


def authorize(folder):
    """A separate operator approval is required in addition to the sealed start plan."""
    seal = folder/"EXECUTE.sha256"
    if not seal.is_file():
        raise RuntimeError("The observed-fit stage is not released")
    batch.check_seal(seal)
    entries = {name: sha for sha,name in batch.seal(seal)}
    assert entries["PLAN.sha256"]==digest(folder/"PLAN.sha256")
    approval, = read(folder/"execution_approval.tsv")
    assert entries["execution_approval.tsv"]==digest(folder/"execution_approval.tsv")
    assert approval["approved"]=="True" and int(approval["max_cpu_seconds"])==len(CANDIDATES)*CPU_CAP
    assert entries["release.tsv"]==RELEASE_SHA and digest(folder/"release.tsv")==RELEASE_SHA
    assert prior_hold()==read(folder/"plan.tsv")[0]["predecessor_sha256"]
    assert entries["rank_cap.tsv"] == digest(folder/"rank_cap.tsv") == "48df94baa026f6172d9a190d92d87c8e629efe94c1069434ee162ed4b4e00ecc"
    ranks = read(folder/"rank_cap.tsv")
    assert len(ranks) == 7 and sum(r["possibly_nonexceeds_if_verified"] == "True" for r in ranks) >= 4


def install_cap():
    """Keep the measured task within its approved CPU allocation."""
    soft,hard=resource.getrlimit(resource.RLIMIT_CPU)
    maximum=CPU_CAP if hard==resource.RLIM_INFINITY else min(hard,CPU_CAP)
    warning=maximum-CPU_RESERVE
    if soft!=resource.RLIM_INFINITY:
        warning=min(soft,warning)
    assert cpu()<warning
    def hit(signum, frame):
        raise BudgetEnd("Observed-fit CPU allocation reached")
    signal.signal(signal.SIGXCPU,hit)
    resource.setrlimit(resource.RLIMIT_CPU,(warning,maximum))
    return warning


def run_worker(slot, directory=OUT):
    assert slot in CANDIDATES
    assert os.environ.get("SLURM_CPUS_PER_TASK")=="1" and all(os.environ.get(v)=="1" for v in THREADS)
    if "SLURM_ARRAY_TASK_ID" in os.environ:
        assert int(os.environ["SLURM_ARRAY_TASK_ID"])==slot
    observed=observed_root(directory)
    authorize(observed)
    batch.check_seal(observed/"PLAN.sha256")
    plan,=read(observed/"plan.tsv")
    assert plan["sha256"]==digest(Path(__file__)) and int(plan["max_cpu_seconds_per_anchor"])==CPU_CAP
    dest=candidate_dir(slot,directory)
    with locked(observed/"locks"/f"{slot:02d}.lock"):
        seal=dest/"FREEZE.sha256"
        if seal.is_file():
            batch.check_seal(dest/"COMPLETE.sha256")
            batch.check_seal(seal)
            return read(dest/"observed_status.tsv")[0]
        started=dest/"execution_started.tsv"
        if started.is_file():
            raise RuntimeError("Prior observed attempt is incomplete; reconcile its CPU charge before retry")
        limit=install_cap()
        write(started,[dict(slot=slot,slurm_job=os.environ.get("SLURM_JOB_ID",""),
                            cpu_cap_seconds=CPU_CAP,timestamp_utc=utc())])
        name,coordinate,_,_=CANDIDATES[slot]
        run=Run(SOURCE)
        production_preflight(run)
        base=run.baseline_x()
        value=registered_value(run.conf,base,name,coordinate)
        fixed=run.conf.constraints(name,value)
        baseline=independent_score(run.model,run.conf.unmap(base)[0])["loss"]
        assert abs(baseline-2090.637631393047)<2e-7 and digest(SOURCE/"baseline_vector.tsv")=="08eb6b96f1a3478f1cbaaf67071ec5c05d1a68020f89193d0ed01aec85270454"
        work=dest/"observed"
        planned=[row for row in read(observed/"start_plan.tsv") if int(row["slot"])==slot]
        assert len(planned)==START_CAP and all(float(row["fixed_value"])==value for row in planned)
        reason="Fewer than two qualifying, separated starts at the feasible floor"
        budget_hit=False
        try:
            for number,row in enumerate(planned,1):
                old=read(work/"attempts.tsv")
                _, accepted=review_arm(run,old,fixed)
                if len(accepted)>=2 and len(old)>=3:
                    break
                if cpu()>=limit-2:
                    raise BudgetEnd("No unspent CPU allowance for another observed fit")
                x=run.conf.vector(row)
                used=[run.start(r) for r in old if r["start_"+run.conf.names[0]]]
                saved=run.execute(work,row["attempt"],name,value,[(row["source"],x)],used,number-1)
                assert np.array_equal(run.start(saved),x)
        except BudgetEnd as e:
            reason=str(e)
            budget_hit=True
        attempts=read(work/"attempts.tsv")
        assert len(attempts)<=START_CAP
        receipts=[]
        for i, fit in enumerate(attempts):
            x=run.start(fit)
            assert np.array_equal(x,apply_fixed(x,fixed))
            margin=float(min(exact_margins(run.model,run.conf.unmap(x)[0])))
            distance=min((active_distance(run.conf,x,run.start(prior),fixed) for prior in attempts[:i]),default=None)
            assert margin>=0 and (distance is None or distance>MATERIAL_SEPARATION)
            receipts.append(dict(attempt=fit["attempt"],source=fit["source"],minimum_donor_margin=margin,
                                 minimum_start_separation=distance if distance is not None else "",
                                 start_native_support=support(run,x),endpoint_native_support=fit["native_support"]))
        write(dest/"actual_starts.tsv",receipts)
        floor,accepted=review_arm(run,attempts,fixed)
        dominates=bool(floor and float(floor["loss"])<baseline-1e-6)
        status="Unresolved"
        rise=signed=""
        if dominates:
            reason="Observed restricted floor improves the production baseline"
        elif len(accepted)>=2 and not budget_hit:
            two=[]
            for fit in accepted[:2]:
                x=run.conf.vector(fit)
                check,_=run.accept(x,run.start(fit),fixed,name,value,fit["attempt"],
                                   "Restricted fit replay","Replay",{},saved=fit)
                assert check["outcome"]=="qualified" and float(check["minimum_margin"])>=0
                two.append(dict(attempt=fit["attempt"],origin=fit["source"],minimum_donor_margin=check["minimum_margin"],
                                loss=check["loss"],stationarity=check["stationarity"],
                                native_support=check["native_support"],replay_status="Verified"))
            fitted=run.conf.vector(accepted[0])
            independent,signed=verify_likelihood_scale(run.model,base,fitted,run.conf)
            assert signed>=-1e-6 and abs(independent-signed)<=2e-7
            rise=max(0.,signed)
            status,reason="Verified","Two independent native fits agree and independently replay"
            write(dest/"qualified_endpoints.tsv",two)
            write(dest/"observed_receipt.tsv",[dict(parameter=name,fixed_value=value,qualifying_starts=len(accepted),
                  feasible_floor=floor["loss"],baseline=baseline)])
            write(dest/"anchors.tsv",[dict(parameter=name,fixed_value=value,attempt=accepted[0]["attempt"],
                  observed_statistic=rise,observed_signed_rise=signed,independent_likelihood_rise=independent,
                  observed_restricted_J=accepted[0]["loss"],frozen_log_count_scale=accepted[0]["sigma"])])
            write(dest/"generator_vectors.tsv",[dict(parameter=name,**{f"x_{k}":v for k,v in zip(run.conf.names,fitted)})])
            write(dest/"baseline_vector.tsv",[{f"x_{k}":v for k,v in zip(run.conf.names,base)}])
        receipt=dict(slot=slot, parameter=name, coordinate=coordinate, value=value, observed_statistic=rise,
                     observed_signed_rise=signed, status=status, reason=reason, completed_starts=len(attempts),
                     qualifying_starts=len(accepted), cpu_seconds=cpu(), cpu_cap_seconds=CPU_CAP,timestamp_utc=utc())
        write(dest/"observed_status.tsv",[receipt])
        batch.write_seal(seal,list(dest.rglob("*.tsv")))
        if status=="Verified":
            audited=audit_observed(dest,run,name,value)
            checked=independent_score(run.model,run.conf.unmap(fitted)[0])
            write(dest/"post_replay.tsv",[dict(status="Verified", observed_statistic=audited["observed_statistic"],
                  native_support=support(run,fitted), **{k:checked[k] for k in ("loss","count_component","death_component","kary_component","sigma")})])
        else:
            write(dest/"post_replay.tsv",[dict(status="Unresolved",reason=reason)])
        batch.write_seal(dest/"COMPLETE.sha256",[seal,dest/"post_replay.tsv"])
        return receipt


def collect(directory=OUT):
    observed=observed_root(directory)
    authorize(observed)
    seal=observed/"COLLECT.sha256"
    with locked(observed/".collect.lock"):
        if seal.is_file():
            batch.check_seal(seal)
            return
        job,=read(observed/"submission.tsv")
        assert int(job["tasks"])==len(CANDIDATES)
        usage=accounting(observed,job["array"],len(CANDIDATES))
        rows=[]
        verified=0
        names=("slot","parameter","coordinate","value","observed_statistic","status","reason","completed_starts","qualifying_starts","cpu_seconds")
        for slot in CANDIDATES:
            dest=candidate_dir(slot,directory)
            if not (dest/"COMPLETE.sha256").is_file():
                name,x,*_=CANDIDATES[slot]
                values=dict(slot=slot,parameter=name,coordinate=x,status="Unresolved",reason="Missing sealed worker receipt")
            else:
                batch.check_seal(dest/"COMPLETE.sha256")
                batch.check_seal(dest/"FREEZE.sha256")
                values,=read(dest/"observed_status.tsv")
                verified+=values["status"]=="Verified"
                assert int(values["slot"])==slot and int(values["completed_starts"])<=START_CAP
            rows.append({key: values.get(key,"") for key in names})
        usage.update(verified=verified,unresolved=len(CANDIDATES)-verified)
        write(observed/"observed_results.tsv",rows)
        write(observed/"accounting.tsv",[usage])
        batch.write_seal(seal,[observed/f for f in ("PLAN.sha256","EXECUTE.sha256","submission.tsv","observed_results.tsv","accounting.tsv","slurm_accounting.tsv")])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("manifest","preflight","freeze","observed","collect"))
    parser.add_argument("slot",nargs="?",type=int)
    parser.add_argument("--directory",type=Path,default=OUT)
    args=parser.parse_args()
    if args.mode=="manifest":
        print(f"Verified {len(manifest())} V6 flank identities.")
    elif args.mode=="preflight":
        controls,starts=preflight()
        print(f"Verified {len(controls)} frozen V6 flank fits and {len(starts)} separate starts. No optimizer calls.")
    elif args.mode=="freeze":
        freeze(args.directory)
    elif args.mode=="collect":
        collect(args.directory)
    else:
        print(run_worker(args.slot,args.directory),flush=True)

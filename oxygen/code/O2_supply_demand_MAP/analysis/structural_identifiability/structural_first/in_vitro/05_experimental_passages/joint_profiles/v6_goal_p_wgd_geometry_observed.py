"""Measured V6 p_wgd restricted-fit contingency. This module never creates bootstrap samples."""
import argparse
from pathlib import Path
import os
import hashlib
import sys

import numpy as np
import calibrate_bootstrap as batch
from bootstrap_pilot import verify_likelihood_scale
from recover_bootstrap_pairs import active_distance, review_arm
from scan import (ARCHIVES, MATERIAL_SEPARATION, Run, STEP2, apply_fixed, choose_start, cpu,
                  digest, exact_margins, independent_score, known, read, write)
from v6_pair_array import locked
from v6_precision_followup import audit_observed, utc
from v6_seven_fresh import preflight
from v6_sides import SOURCE, registered_value

NAME = "p_wgd"
ROUND = "20261204_v6_endpoint_confirmation_01/rounds"
PARENT = "20261124_joint_support_v6_01/batch_024/slot_2"
OUTPUT = ARCHIVES / "20261205_v6_goal_p_wgd_geometry_observed_01"
COMPANION = ARCHIVES / "20261205_v6_goal_p_wgd_094_companion_01/stages/stage_01"
RECOVERY = ARCHIVES / "20261205_v6_goal_p_wgd_096_recovery_01/recovery/stage_01"
# Desired sign, normalized coordinate, feasible native proxy and source rank threshold.
SLOTS = {
    1: ("R", .9425, 3.2711571350496342, 3.2865067707662092,
        (ROUND+"/round_012/anchors/p_wgd_upper_08", PARENT)),
    2: ("E", .9625, 3.549594442055877, 3.5261353844737187,
        (ROUND+"/round_006/anchors/p_wgd_upper", ROUND+"/round_003/anchors/p_wgd_upper")),
}
THREADS = ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS",
           "NUMEXPR_NUM_THREADS","VECLIB_MAXIMUM_THREADS")
PLAN_FILES = ("control.tsv","sources.tsv","starts.tsv","plan.tsv")


def require(condition, detail):
    if not condition:
        raise RuntimeError(detail)


def checked_seal(path, names):
    batch.check_seal(path)
    files = dict((n,h) for h,n in batch.seal(path))
    require(set(names) <= files.keys(), f"Incomplete seal {path}")
    return files


def replay_start(run, x, fixed, earlier):
    raw = run.conf.unmap(x)[0]
    require(np.array_equal(x,apply_fixed(x,fixed)) and np.all((x>=0)&(x<=1)), "Invalid frozen vector")
    required = min(exact_margins(run.model,raw))
    gap = min((active_distance(run.conf,x,old,fixed) for old in earlier), default=float("inf"))
    require(required >= 0 and gap > MATERIAL_SEPARATION, "Feasibility or material separation failed")
    value = independent_score(run.model,raw)["loss"]
    require(abs(run.model.score(raw)["loss"]-value)<2e-7, "Starting-point score mismatch")
    return float(required), float(gap), float(value)


def evidence(run):
    c=run.conf
    control=preflight(run)
    base=run.baseline_x()
    J=independent_score(run.model,c.unmap(base)[0])["loss"]
    require(digest(SOURCE/"baseline_vector.tsv")=="08eb6b96f1a3478f1cbaaf67071ec5c05d1a68020f89193d0ed01aec85270454"
            and abs(J-2090.637631393047)<2e-7 and len(c.names)==21 and
            run.model.kary.shape==(6,133) and len(exact_margins(run.model,c.unmap(base)[0]))==110
            and np.array_equal(run.model.indices[run.model.death_log_index],run.model.classifier_slots),
            "Strict-inheritance V6 baseline or readout contract changed")
    native=digest(Path(os.environ["V6_NATIVE_LIB"]))
    require(native=="838d82bd1f0a92085ff5212ab5718f309b1c1556d91bb26ab066d443c1e51168",
            "Native V6 shared library changed")
    modules=("scan","profile_model","profile_run","solve_local","review_support","runtime",
             "recover_bootstrap_pairs","bootstrap_pilot","v6_precision_followup","calibrate_bootstrap")
    hashes=" ".join(n+":"+digest(Path(sys.modules[n].__file__)) for n in modules)
    return dict(control,baseline_score=J,baseline_vector_sha256=digest(SOURCE/"baseline_vector.tsv"),
                native_library_sha256=native,native_modules_sha256=hashlib.sha256(hashes.encode()).hexdigest(),
                independent_origin_sha256=digest(STEP2/"selected_no_loading.tsv"))


def recipes(run):
    control=evidence(run)
    c=run.conf
    independent,=([label,vector] for label,vector in known(c) if label=="selected_no_loading.tsv")
    rows=[];sources=[]
    for slot,(side,x,proxy,threshold,dirs) in SLOTS.items():
        values=[];vectors=[]
        for name in dirs:
            p=ARCHIVES/name
            meta,=read(p/"anchors.tsv")
            v=float(meta["fixed_value"])
            saved=audit_observed(p,run,NAME,v)
            row,=read(p/"generator_vectors.tsv")
            values.append(c.target_coordinate(NAME,v));vectors.append(c.vector(row))
            sources.append(dict(slot=slot,source=name,target=NAME,fixed_value=v,seal=digest(p/"FREEZE.sha256"),
                                vector_sha256=digest(p/"generator_vectors.tsv"),verified_T=saved["replayed_statistic"]))
        lo,hi=values
        require(lo<x<hi, "Anchors do not bracket the target")
        weight=(x-lo)/(hi-lo)
        value=registered_value(c,run.baseline_x(),NAME,x);fixed=c.constraints(NAME,value)
        interpolated=apply_fixed((1-weight)*vectors[0]+weight*vectors[1],fixed)
        starts=[]
        for idx,(origin,v) in enumerate((("Matched adjacent-generator interpolation",interpolated),independent),1):
            z=apply_fixed(v,fixed)
            margin,gap,J=replay_start(run,z,fixed,starts)
            if idx==1:
                require(abs(J-control["baseline_score"]-proxy)<2e-7, "Pinned continuation score changed")
            selected=choose_start(run.model,c,fixed,[(origin,z)],starts,float("inf"),0)
            require(selected is not None and selected[0]==origin and np.array_equal(selected[1],z),
                    "Native interface would substitute a different optimizer start")
            starts.append(z)
            rows.append(dict(slot=slot,index=idx,attempt=f"geometry_{slot}_{idx}",role=side,
                             target=NAME,coordinate=x,value=value,origin=origin,min_margin=margin,
                             separation="" if idx==1 else gap,independent_J=J,proxy_T=proxy,
                             foreign_rank_threshold=threshold,
                             **{f"x_{n}":v for n,v in zip(c.names,z)}))
    return control,sources,rows


def freeze(folder):
    with locked(folder/"freeze.lock"):
        if (folder/"PLAN.sha256").exists():
            verify_plan(folder)
            return
        control,sources,rows=recipes(Run(SOURCE))
        receipt=digest(RECOVERY/"recovery_results.tsv")
        require(receipt=="791de53b48dad99e47ae68e850ce06a4380ab25a74170b4cf5c3ed8329fbcb93" and
                checked_seal(RECOVERY/"COLLECT.sha256",["recovery_results.tsv"])["recovery_results.tsv"]==receipt,
                "Foreign transport recovery changed")
        write(folder/"control.tsv",[control]);write(folder/"sources.tsv",sources)
        write(folder/"starts.tsv",rows)
        write(folder/"plan.tsv",[dict(module_sha256=digest(Path(__file__)),starts=4,per_target=2,
                                      data_contract="J",bootstrap="Disabled",qos="xlarge",wall="04:00:00",
                                      recovery_sha256=receipt,reference_score=control["baseline_score"])])
        batch.write_seal(folder/"PLAN.sha256",[folder/name for name in PLAN_FILES])
        verify_plan(folder)


def verify_plan(folder):
    checked_seal(folder/"PLAN.sha256",PLAN_FILES)
    plan,=read(folder/"plan.tsv");r=read(folder/"starts.tsv")
    require(plan["module_sha256"]==digest(Path(__file__)) and plan["starts"]=="4" and
            plan["per_target"]=="2" and len(r)==4 and
            [(int(v["slot"]),int(v["index"])) for v in r]==[(1,1),(1,2),(2,1),(2,2)],
            "Frozen request or adapter changed")
    for f in read(folder/"sources.tsv"):
        p=ARCHIVES/f["source"]
        require(digest(p/"FREEZE.sha256")==f["seal"] and digest(p/"generator_vectors.tsv")==f["vector_sha256"],
                "Measurand source changed")
    return r


def companion_failed(record):
    require(record["phase"]=="Screening" and record["parameter"]==NAME and record["target"]=="Retained" and
            abs(float(record["coordinate"])-.94)<1e-12 and record["quality_pass"]=="True" and
            record["endpoint_eligible"]=="False" and record["inherited"]=="0" and
            int(record["fresh_total"])==1599 and int(record["fresh_unrun"])==0 and
            int(record["fresh_verified"])+int(record["fresh_unresolved"])==1599 and
            abs(float(record["observed_statistic"])-3.237777339787044)<2e-7,
            "The isolated 1599-pair .94 companion is not final or failed numerical quality")
    require(0<=int(record["fresh_exceedances"])<=int(record["fresh_verified"]),"Invalid companion count")
    return int(record["fresh_exceedances"])<95


def release(folder):
    require(folder.resolve()==OUTPUT.resolve(),"Approval must name the isolated production output")
    with locked(folder/"release.lock"):
        verify_plan(folder)
        seal=COMPANION/"COLLECT.sha256"
        checked_seal(seal,["anchor_results.tsv"])
        result,=read(COMPANION/"anchor_results.tsv")
        require(companion_failed(result),"Companion passed its retention gate; contingency is closed")
        receipt=dict(plan_sha256=digest(folder/"PLAN.sha256"),companion_sha256=digest(seal),
                     companion_verified_exceedances=result["fresh_exceedances"],allowed="Measured fits only",
                     maximum_invocations=4,utc=utc())
        if not (folder/"EXECUTE.sha256").exists():
            write(folder/"approval.tsv",[receipt])
            batch.write_seal(folder/"EXECUTE.sha256",[folder/"PLAN.sha256",folder/"approval.tsv"])
        checked_seal(folder/"EXECUTE.sha256",["PLAN.sha256","approval.tsv"])
        old,=read(folder/"approval.tsv")
        require(all(old[k]==str(v) for k,v in receipt.items() if k!="utc"),"Approval receipts differ")


def observed(folder,slot):
    require(folder.resolve()==OUTPUT.resolve(),"Wrong output path")
    plan=verify_plan(folder)
    checked_seal(folder/"EXECUTE.sha256",["PLAN.sha256","approval.tsv"])
    approval,=read(folder/"approval.tsv")
    require(approval["maximum_invocations"]=="4" and approval["allowed"]=="Measured fits only" and
            approval["plan_sha256"]==digest(folder/"PLAN.sha256") and
            approval["companion_sha256"]==digest(COMPANION/"COLLECT.sha256"),"Approval or screen changed")
    checked_seal(COMPANION/"COLLECT.sha256",["anchor_results.tsv"])
    require(companion_failed(read(COMPANION/"anchor_results.tsv")[0]),"Companion did not fail its gate")
    require(os.environ.get("SLURM_ARRAY_TASK_ID")==str(slot) and os.environ.get("SLURM_CPUS_PER_TASK")=="1"
            and all(os.environ.get(k)=="1" for k in THREADS),"Wrong Slurm slot or threading")
    dest=folder/f"point_{slot:02d}";work=dest/"observed";seal=dest/"FREEZE.sha256"
    with locked(folder/f"slot_{slot}.lock"):
        terminal=dest/"COMPLETE.sha256"
        if terminal.is_file():
            checked_seal(terminal,["FREEZE.sha256","post_replay.tsv"])
            checked_seal(seal,["status.tsv","endpoint_replays.tsv"])
            return
        require(not dest.exists(),"Incomplete prior dispatch; do not repeat a fit")
        write(dest/"started.tsv",[dict(slot=slot,job=os.environ["SLURM_JOB_ID"],utc=utc())])
        run=Run(SOURCE);c=run.conf;ctrl=evidence(run);base=run.baseline_x()
        frozen,=read(folder/"control.tsv")
        require(all(str(v)==frozen[k] for k,v in ctrl.items() if k!="baseline_score")
                and abs(float(frozen["baseline_score"])-ctrl["baseline_score"])<2e-7,
                "Frozen experimental inputs or numerical runtime changed")
        records=[r for r in plan if int(r["slot"])==slot]
        side,x,proxy,threshold,_=SLOTS[slot];value=registered_value(c,base,NAME,x)
        fixed=c.constraints(NAME,value);origins=[]
        for i,r in enumerate(records):
            z=c.vector(r);margin,gap,J=replay_start(run,z,fixed,origins)
            require(float(r["value"])==value and abs(J-float(r["independent_J"]))<2e-7,"Frozen start changed")
            direct=choose_start(run.model,c,fixed,[(r["origin"],z)],origins,float("inf"),0)
            require(direct is not None and direct[0]==r["origin"] and np.array_equal(direct[1],z),
                    "Native selector would change the recorded start")
            fit=run.execute(work,r["attempt"],NAME,value,[(r["origin"],z)],origins,i)
            require(np.array_equal(run.start(fit),z) and fit["source"]==r["origin"],"Start-injection mismatch")
            origins.append(z)
        attempts=read(work/"attempts.tsv")
        require([v["attempt"] for v in attempts]==[v["attempt"] for v in records],"Dispatch ledger mismatch")
        replay=[];floor,qualified=review_arm(run,attempts,fixed)
        for a in attempts:
            if not a["loss"]:
                replay.append(dict(attempt=a["attempt"],outcome=a["outcome"],replay="No saved endpoint",J="",independent_delta="",signed_delta=""))
                continue
            z=c.vector(a);check,_=run.accept(z,run.start(a),fixed,NAME,value,a["attempt"],a["source"],
                                            "Independent native replay",{},saved=a)
            ell,T=verify_likelihood_scale(run.model,base,z,c)
            require(check["outcome"]==a["outcome"] and abs(T-ell)<=2e-7,"Endpoint replay mismatch")
            replay.append(dict(attempt=a["attempt"],outcome=a["outcome"],replay="Verified",
                               J=check["loss"],independent_delta=ell,signed_delta=T))
        write(dest/"endpoint_replays.tsv",replay)
        witness=min(float(v["independent_J"]) for v in records)
        ok=bool(floor and len(qualified)==2 and float(floor["loss"])>=ctrl["baseline_score"]-1e-6
                and float(qualified[0]["loss"])<=witness+2e-7)
        stat="";transport="Unavailable"
        if ok:
            selected=qualified[0];z=c.vector(selected);ell,signed=verify_likelihood_scale(run.model,base,z,c)
            require(signed>=-1e-6 and abs(signed-ell)<=2e-7,"Nested contrast failed")
            stat=max(0.,signed);transport="Persists" if (stat<=threshold if side=="R" else stat>threshold) else "Lost"
            write(dest/"anchors.tsv",[dict(parameter=NAME,fixed_value=value,attempt=selected["attempt"],
                 observed_statistic=stat,observed_signed_rise=signed,independent_likelihood_rise=ell,
                 observed_restricted_J=selected["loss"],frozen_log_count_scale=selected["sigma"])])
            write(dest/"observed_receipt.tsv",[dict(parameter=NAME,fixed_value=value,qualifying_starts=2,
                 feasible_floor=floor["loss"],baseline=ctrl["baseline_score"])])
            write(dest/"generator_vectors.tsv",[dict(parameter=NAME,**{"x_"+n:v for n,v in zip(c.names,z)})])
            write(dest/"baseline_vector.tsv",[{"x_"+n:v for n,v in zip(c.names,base)}])
        write(dest/"status.tsv",[dict(slot=slot,coordinate=x,native_status="Verified" if ok else "Unresolved",
             objective_rise=stat,observed_attempts=len(attempts),qualifying_starts=len(qualified),proxy_T=proxy,
             foreign_rank_threshold=threshold,foreign_sensitivity=transport,classification="Observed only",
             cpu_seconds=cpu(),utc=utc())])
        batch.write_seal(seal,sorted(dest.rglob("*.tsv")))
        if ok:
            final=audit_observed(dest,run,NAME,value)
            summary=dict(audit="Independent native packet replay passed",signed_rise=final["replayed_statistic"])
        else:
            summary=dict(audit="Unresolved after the two registered invocations",signed_rise="")
        write(dest/"post_replay.tsv",[summary])
        batch.write_seal(terminal,[seal,dest/"post_replay.tsv"])


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("mode",choices=["freeze","release","observed"])
    p.add_argument("--directory",type=Path,default=OUTPUT);p.add_argument("--slot",choices=[1,2],type=int)
    a=p.parse_args()
    require(__debug__,"Python -O disables checks in upstream native code")
    if a.mode=="freeze":freeze(a.directory)
    elif a.mode=="release":release(a.directory)
    elif a.slot is None:p.error("--slot required for observed")
    else:observed(a.directory,a.slot)


if __name__=="__main__":main()

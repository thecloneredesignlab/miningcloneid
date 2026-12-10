"""Run only explicitly released, fixed-size V6 post-V7 endpoint calibration stages."""

import argparse
from collections import Counter
import os
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory
from time import perf_counter

import calibrate_bootstrap as batch
from scan import ARCHIVES, Run, cpu, digest, read, write
from v6_anchor_rotation_runtime import physical_observed
from v6_pair_array import ArrayRefits, locked, pair_dir
from v6_precision_followup import STATIC_FILES, archive_records, audit_observed, original_slots, utc
from v6_precision_pairs import precision
from v6_seven_fresh import historical_seed_index, preflight as production_preflight
from v6_sides import SOURCE
from v6_target_recovery import accounting


OUT = ARCHIVES / "20261205_v6_postv7_execution_01"
REGISTER = ARCHIVES / "20261205_v6_anchor_rotation_01"
ROOT_SEED = 2046120506
FIXTURE_ROOT = 2046120598
SEED_BLOCK = 30000
SCREEN_COUNT = 799
CONFIRM_CAP = 12800
SHARD = 256
HEADER = b"task_id\treplicate\tseed\tstate_sha256\n"
GATES = ("scientific_pass", "independent_pass", "technical_pass", "release")
SCREEN = {11: ("k_o_mis", .22, "Retained"), 12: ("k_o_mis", .24, "Excluded"),
          13: ("p_wgd", .93, "Excluded"), 14: ("gamma_mu", .99, "Excluded")}
PRIMARY = (12, 13)
OPTIONAL = (11, 14)
CONFIRM = {"k_o_mis": {(.22, "Retained"), (.24, "Excluded")},
           "p_wgd": {(.91, "Retained"), (.93, "Excluded")},
           "gamma_mu": {(.98, "Retained"), (.99, "Excluded")}}


def stage_dir(stage, directory=OUT):
    return Path(directory) / "stages" / f"stage_{stage:02d}"


def proof_row(stage, approval):
    """Authenticate an externally issued scientific decision before freezing any draw."""
    approval = Path(approval)
    assert approval.name == "APPROVAL.sha256"
    batch.check_seal(approval)
    indexed = {name: sha for sha, name in batch.seal(approval)}
    assert "release.tsv" in indexed and all(Path(name).name == name for name in indexed)
    evidence = {sha for name, sha in indexed.items() if name != "release.tsv"}
    release = approval.parent / "release.tsv"
    rows = read(release)
    assert rows and len({r["stage"] for r in rows}) == len(rows)
    assert all(r[k] == "True" for r in rows for k in GATES)
    assert len({r["phase"] for r in rows}) == 1
    row, = [r for r in rows if int(r["stage"]) == stage]
    for r in rows:
        assert r["side"] == "Upper"
        assert r["science_evidence_sha256"] in evidence
    if row["phase"] == "Screening":
        assert len(rows) <= 3 and len({int(r["stage"]) for r in rows} & set(OPTIONAL)) <= 1
        for r in rows:
            assert (r["parameter"], float(r["coordinate"]), r["target"]) == SCREEN[int(r["stage"])]
            assert int(r["new_pairs"]) == SCREEN_COUNT
    else:
        assert row["phase"] == "Confirmation"
        assert len(rows) <= 2 and len({r["parameter"] for r in rows}) == 1
        assert len({r["route"] for r in rows}) == 1 and row["route"]
        assert len({float(r["coordinate"]) for r in rows}) == len(rows)
        assert all(r["existing_199_in_pool"] == "True" for r in rows)
        assert all((float(r["coordinate"]), r["target"]) in CONFIRM[r["parameter"]] and
                   21 <= int(r["stage"]) <= 99 and int(r["new_pairs"]) > 0 for r in rows)
        assert sum(int(r["new_pairs"]) for r in rows) <= CONFIRM_CAP
    return row, approval


def point_source(row):
    batch.check_seal(REGISTER / "FINAL.sha256")
    coord, name = float(row["coordinate"]), row["parameter"]
    point, = [r for r in read(REGISTER / "tested_values.tsv") if r["parameter"] == name and
              abs(float(r["coordinate"])-coord) < 1e-12]
    generator = physical_observed(point["packet"])
    registered = ARCHIVES / point["packet"]
    batch.check_seal(registered / "FREEZE.sha256")
    batch.check_seal(generator / "FREEZE.sha256")
    assert all(digest(generator / f) == digest(registered / f) for f in STATIC_FILES)
    return point, generator


def slot_seed(plan, index):
    stage, n, initial, root = (int(plan[key]) for key in ("stage", "fresh", "inherited", "root_seed"))
    assert 1 <= index <= n < SEED_BLOCK
    replicate = initial + index
    return dict(parameter=plan["parameter"], root_seed=str(root), batch_size=str(SEED_BLOCK),
                anchor_code=str(stage), replicate=str(replicate),
                seed=str(root*10000000+stage*SEED_BLOCK+replicate),
                rng="PCG64 via NumPy SeedSequence",
                state_sha256=batch.state_hash([root, SEED_BLOCK, stage, replicate]))


def slot_line(index, slot):
    return (f'{index:05d}\t{int(slot["replicate"]):05d}\t{slot["seed"]}\t{slot["state_sha256"]}\n').encode()


def write_index(path, plan, used):
    width = len(slot_line(1, slot_seed(plan, 1)))
    pending = path.with_suffix(".tmp")
    try:
        with pending.open("wb") as stream:
            stream.write(HEADER)
            for i in range(1, int(plan["fresh"])+1):
                row = slot_seed(plan, i)
                for key in ("seed", "state_sha256"):
                    assert row[key] not in used[key], (key, row[key])
                    used[key].add(row[key])
                line = slot_line(i, row)
                assert len(line) == width
                stream.write(line)
        pending.replace(path)
    finally:
        if pending.is_file():
            pending.unlink()
    return width


def read_index(path, plan, index):
    row = slot_seed(plan, index)
    width = int(plan["slot_width"])
    with path.open("rb") as stream:
        assert stream.read(len(HEADER)) == HEADER
        stream.seek(len(HEADER)+(index-1)*width)
        assert stream.read(width) == slot_line(index, row)
    return row


def scan_history():
    """Index prior V6/V7 registered seed identifiers and entropy fingerprints."""
    old, indexed = historical_seed_index(), set()
    roots = [ARCHIVES]
    if "V6_ROOT" in os.environ:
        sibling = Path(os.environ["V6_ROOT"]).parent / "20261127_joint_flow_support_v7_hpc_01"
        roots.append(sibling / "results/synthetic_identifiability")
    for root in roots:
        for top in root.iterdir():
            if not top.is_dir() or not any(t in top.name.lower() for t in ("_v6_", "_v7_", "_joint_support_")):
                continue
            for base, folders, names in os.walk(top):
                manifest_names = {"seed_manifest.tsv", "seeds.tsv", "all_seeds.tsv"}.intersection(names)
                leaves = {"pairs", "shards", "logs", "locks", "recovery", "venv", ".git", "run"}
                # V7 writes the full cohort next to draws; draw folders hold per-pair receipts.
                if "seeds.tsv" in manifest_names:
                    leaves.add("draws")
                # V7's large arrays store one scheduling status per replicate here.
                if "admissions" in folders and "anchors" in folders:
                    lane = Path(base)
                    if (lane / "anchors" / lane.name / "seeds.tsv").is_file():
                        leaves.add("admissions")
                folders[:] = [n for n in folders if n not in leaves]
                for name in manifest_names:
                    path = (Path(base) / name).resolve()
                    if path in indexed:
                        continue
                    indexed.add(path)
                    for row in read(path):
                        if row.get("seed"):
                            old["seed"].add(row["seed"])
                        state = row.get("state_sha256") or row.get("rng_state_sha256")
                        if not state and row.get("entropy"):
                            state = batch.state_hash([int(n) for n in row["entropy"].split()])
                        if state:
                            old["state_sha256"].add(state)
    return old, len(indexed)


def collect_seed_index(directory, exclude):
    old, count = scan_history()
    for prior_stage in Path(directory).glob("stages/stage_*"):
        if prior_stage == exclude:
            continue
        plan = read(prior_stage / "plan.tsv")
        if not plan:
            continue
        spec, = plan
        check = prior_stage / "PLAN.sha256"
        batch.check_seal(check)
        for i in range(1, int(spec["fresh"])+1):
            known = slot_seed(spec, i)
            for key in ("seed", "state_sha256"):
                old[key].add(known[key])
    return old, count


def prepare(run, stage, approval, directory=OUT):
    """Freeze registered observed inputs and exact seeds only after the stage receives approval."""
    row, approved_path = proof_row(stage, approval)
    directory = Path(directory)
    folder = stage_dir(stage, directory)
    with locked(directory / ".plan.lock"):
        folder.mkdir(parents=True, exist_ok=True)
        seal = folder / "PLAN.sha256"
        approved = digest(Path(approval))
        if seal.is_file():
            batch.check_seal(seal)
            spec, = read(folder / "plan.tsv")
            assert spec["approval_sha256"] == approved
            return spec
        if stage in OPTIONAL:
            for first in PRIMARY:
                collection = stage_dir(first, directory) / "COLLECT.sha256"
                if not collection.is_file():
                    raise RuntimeError("The optional screen awaits both primary collections")
                batch.check_seal(collection)
            used = directory / "optional_screen.tsv"
            claim = dict(stage=str(stage), approval_sha256=approved)
            if used.is_file():
                assert read(used) == [claim]
            else:
                write(used, [claim])
        if row["phase"] == "Confirmation":
            for prior in sorted((directory / "stages").glob("stage_*")):
                if prior == folder or not (prior / "PLAN.sha256").is_file():
                    continue
                spec, = read(prior / "plan.tsv")
                if spec["phase"] == "Confirmation":
                    batch.check_seal(prior / "PLAN.sha256")
                    assert spec["approval_sha256"] == approved
            chosen = directory / "confirmation_route.tsv"
            previous = read(chosen)
            claim = dict(route=row["route"], parameter=row["parameter"], approval_sha256=approved)
            if previous:
                assert previous == [claim]
            else:
                write(chosen, [claim])
        production_preflight(run)
        point, generator = point_source(row)
        name, coord, value = row["parameter"], float(row["coordinate"]), float(point["value"])
        assert abs(run.conf.target_coordinate(name,value)-coord) < 1e-12
        replay = audit_observed(generator,run,name,value)
        if row["phase"] == "Confirmation" and row["existing_199_in_pool"] == "True":
            history = original_slots(generator,name)
            old_pairs = archive_records(generator,name,history)
            assert len(history) == len(old_pairs) == 199
            write(folder / "prior_pairs.tsv", old_pairs)
        else:
            history, old_pairs = [], []
        initial, n = len(history), int(row["new_pairs"])
        plan = dict(stage=stage, phase=row["phase"], parameter=name, side=row["side"], coordinate=coord,
                    value=value, target=row["target"], inherited=initial, fresh=n, total=initial+n, root_seed=ROOT_SEED,
                    observed_statistic=replay["observed_statistic"], generator_packet=str(generator.relative_to(ARCHIVES)),
                    generator_sha256=digest(generator/"FREEZE.sha256"), approval_sha256=approved,
                    science_evidence_sha256=row["science_evidence_sha256"], pilot_draws_inherited=0,
                    runtime_sha256=digest(Path(__file__)))
        seed_index, manifests = collect_seed_index(directory, folder)
        plan.update(historical_manifests=manifests)
        plan["slot_width"] = write_index(folder/"indexed_seed_manifest.tsv",plan,seed_index)
        anchor = folder / "anchor"
        anchor.mkdir(exist_ok=True)
        for file in STATIC_FILES:
            copyfile(generator/file,anchor/file)
        batch.write_seal(anchor/"FREEZE.sha256",[anchor/file for file in STATIC_FILES])
        write(folder/"observed_replay.tsv",[replay])
        write(folder/"release_row.tsv",[row])
        snapshot = folder / "approval"
        snapshot.mkdir(exist_ok=True)
        for source in [approved_path, *(approved_path.parent / n for _, n in batch.seal(approved_path))]:
            copyfile(source, snapshot / source.name)
        batch.check_seal(snapshot / "APPROVAL.sha256")
        write(folder/"plan.tsv",[plan])
        files = [folder/f for f in ("plan.tsv","indexed_seed_manifest.tsv","observed_replay.tsv",
                                  "release_row.tsv","approval/APPROVAL.sha256","anchor/FREEZE.sha256")]
        if old_pairs:
            files.append(folder/"prior_pairs.tsv")
        batch.write_seal(seal,files)
        return plan


def verify_controls(folder):
    """Protect small worker inputs without rehashing the whole manifest for every slot."""
    plan = folder / "PLAN.sha256"
    if not plan.is_file():
        raise RuntimeError("No scientifically released, frozen plan")
    entries = {name: sha for sha,name in batch.seal(plan)}
    for key in ("plan.tsv","release_row.tsv","approval/APPROVAL.sha256","anchor/FREEZE.sha256"):
        assert digest(folder/key) == entries[key]
    spec, = read(folder/"plan.tsv")
    row, = read(folder/"release_row.tsv")
    assert all(row[k]=="True" for k in GATES)
    assert (spec["phase"],spec["stage"],spec["fresh"],spec["parameter"]) == (
        row["phase"],row["stage"],row["new_pairs"],row["parameter"])
    assert spec["runtime_sha256"] == digest(Path(__file__))
    batch.check_seal(folder/"anchor/FREEZE.sha256")
    return spec


def array_options(stage, directory=OUT):
    """Return options only. An authorized operator handles submission."""
    side = verify_controls(stage_dir(stage,directory))
    return ("--qos=xxlarge","--ntasks=1","--cpus-per-task=1","--time=12:00:00",
            f'--array=1-{int(side["fresh"])}')


def pair_location(folder, spec, index):
    bucket = folder/"shards"/f"shard_{(index-1)//SHARD:03d}"
    return bucket,pair_dir(bucket,spec["parameter"],int(spec["inherited"])+index)


def completed(bucket, place, spec, slot):
    result, = read(place/"pair.tsv")
    assert (result["seed"],result["replicate"],result["parameter"],float(result["fixed_value"])) == (
        slot["seed"],slot["replicate"],spec["parameter"],float(spec["value"]))
    batch.pair_receipt(bucket,result)
    return result


def run_pair(stage, directory=OUT):
    assert all(os.environ.get(k)=="1" for k in ("SLURM_CPUS_PER_TASK","OPENBLAS_NUM_THREADS",
        "OMP_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS",
        "NUMEXPR_NUM_THREADS","VECLIB_MAXIMUM_THREADS"))
    index=int(os.environ["SLURM_ARRAY_TASK_ID"])
    folder=stage_dir(stage,directory)
    spec=verify_controls(folder)
    slot=read_index(folder/"indexed_seed_manifest.tsv",spec,index)
    bucket,place=pair_location(folder,spec,index)
    with locked(bucket/"locks"/f"{index:05d}.lock"):
        seal=place/"PAIR.sha256"
        if seal.is_file():
            batch.check_seal(seal)
            return
        began=cpu()
        start=place/"attempt_started.tsv"
        if not start.is_file():
            write(start,[dict(seed=slot["seed"],worker=index,timestamp_utc=utc())])
        else:
            assert read(start)[0]["seed"]==slot["seed"]
        try:
            if not (place/"pair.tsv").is_file():
                fit=ArrayRefits(folder/"anchor",spec["parameter"])
                assert fit.value==float(spec["value"])
                fit.pair(slot,place)
            result=completed(bucket,place,spec,slot)
            write(place/"execution.tsv",[dict(seed=slot["seed"],status=result["status"],
                                             cpu_seconds=cpu()-began,timestamp_utc=utc())])
        except Exception as error:
            write(place/"technical_failure.tsv",[dict(seed=slot["seed"],error_type=type(error).__name__,
                  cpu_seconds=cpu()-began,timestamp_utc=utc())],append=True)
            raise
        batch.write_seal(seal,[p for p in place.glob("*.tsv")])


def collect(stage, directory=OUT):
    folder=stage_dir(stage,directory)
    with locked(folder/".collect.lock"):
        ready=folder/"COLLECT.sha256"
        if ready.is_file():
            batch.check_seal(ready)
            return read(folder/"anchor_results.tsv")[0]
        spec=verify_controls(folder)
        batch.check_seal(folder/"PLAN.sha256")
        job,=read(folder/"submission.tsv")
        initial,n,total=(int(spec[k]) for k in ("inherited","fresh","total"))
        assert int(job["tasks"])==n and total==initial+n
        charge=accounting(folder,job["array"],n)
        records={int(row["replicate"]):row for row in read(folder/"prior_pairs.tsv")}
        assert set(records)==set(range(1,initial+1))
        details=[]
        for index in range(1,n+1):
            slot=read_index(folder/"indexed_seed_manifest.tsv",spec,index)
            bucket,place=pair_location(folder,spec,index)
            seal=place/"PAIR.sha256"
            status,reason,receipt,time="unrun","Missing worker start","",""
            if seal.is_file():
                batch.check_seal(seal)
                row=completed(bucket,place,spec,slot)
                status,reason,receipt=row["status"],row["reason"],digest(seal)
                timing,=read(place/"execution.tsv")
                time=timing["cpu_seconds"]
                records[initial+index]=row
            elif (place/"attempt_started.tsv").is_file():
                status,reason="unresolved","Missing terminal scientific receipt"
                records[initial+index]=dict(status=status)
            details.append(dict(task_id=index,replicate=slot["replicate"],seed=slot["seed"],
                                result=status,reason=reason,per_task_cpu_seconds=time,receipt_sha256=receipt))
        summary=precision(records,total,float(spec["observed_statistic"]),initial)
        counts=Counter(r["result"] for r in details)
        assert sum(counts.values())==n and summary["fresh_total"]==n
        infrastructure_unknown = sum(not r["receipt_sha256"] for r in details)
        quality_pass = max(infrastructure_unknown, int(charge["red_task_nonzero_exits"])) <= max(4, .01*n)
        charge.update(verified=counts["verified"],unresolved=counts["unresolved"],unrun=counts["unrun"],
                      infrastructure_unknown=infrastructure_unknown,quality_pass=quality_pass)
        result=dict(spec,**summary,quality_pass=quality_pass,
                    endpoint_eligible=spec["phase"]=="Confirmation" and quality_pass)
        if not quality_pass:
            result.update(numerical_decision=result["decision"],decision="Inconclusive")
        write(folder/"pair_dispositions.tsv",details)
        write(folder/"anchor_results.tsv",[result])
        write(folder/"accounting.tsv",[charge])
        batch.write_seal(ready,[folder/f for f in ("PLAN.sha256","submission.tsv","slurm_accounting.tsv",
                                                  "pair_dispositions.tsv","anchor_results.tsv","accounting.tsv")])
        return result


def fixture():
    began=perf_counter()
    used,manifests=scan_history()
    with TemporaryDirectory(prefix="v6-postv7-fixture-") as tmp:
        base=Path(tmp)
        plans=[dict(stage=i,parameter="k_o_mis",fresh=SCREEN_COUNT,inherited=0,root_seed=FIXTURE_ROOT)
               for i in (11,12,13)]
        plans.extend(dict(stage=i,parameter="k_o_mis",fresh=n,inherited=199,root_seed=FIXTURE_ROOT)
                     for i,n in ((21,6400),(22,6400)))
        first=[]
        for spec in plans:
            path=base/(str(spec["stage"])+".tsv")
            spec["slot_width"]=write_index(path,spec,used)
            first.append(read_index(path,spec,1)["seed"])
            assert int(read_index(path,spec,spec["fresh"])["replicate"])==spec["inherited"]+spec["fresh"]
        assert len(first)==len(set(first))
        assert sum(x["fresh"] for x in plans if x["stage"]>=21)==CONFIRM_CAP
        s=precision({1:dict(status="unresolved")},SCREEN_COUNT,1.,0)
        assert (s["fresh_total"],s["fresh_unresolved"],s["fresh_unrun"],s["fresh_add_one_upper"]) == (
            SCREEN_COUNT,1,SCREEN_COUNT-1,1.)
        z=precision({i:dict(status="verified",statistic=0.) for i in range(1,200)},6599,1.,199)
        assert z["fresh_total"]==6400 and z["fresh_unrun"]==6400 and z["pooled_unrun"]==6400
        try:
            verify_controls(base)
        except RuntimeError:
            pass
        else:
            raise AssertionError("Unapproved worker accepted")
    return dict(status="Passed",screens=3,screen_count=SCREEN_COUNT,confirmation_cap=CONFIRM_CAP,
                history_manifests=manifests,max_index_bytes=len(HEADER)+plans[-1]["slot_width"],
                full_failure_denominators=True,preapproval_worker_blocked=True,
                synthetic_observations=0,optimizer_calls=0,elapsed_seconds=perf_counter()-began,timestamp_utc=utc())


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("fixture","prepare","array-options","pair","collect"))
    parser.add_argument("stage",type=int,nargs="?",default=11)
    parser.add_argument("--approval",type=Path)
    parser.add_argument("--directory",type=Path,default=OUT)
    args=parser.parse_args()
    if args.mode=="fixture":
        print(fixture())
    elif args.mode=="prepare":
        print(prepare(Run(SOURCE),args.stage,args.approval,args.directory))
    elif args.mode=="array-options":
        print(" ".join(array_options(args.stage,args.directory)))
    elif args.mode=="pair":
        run_pair(args.stage,args.directory)
    else:
        print(collect(args.stage,args.directory))

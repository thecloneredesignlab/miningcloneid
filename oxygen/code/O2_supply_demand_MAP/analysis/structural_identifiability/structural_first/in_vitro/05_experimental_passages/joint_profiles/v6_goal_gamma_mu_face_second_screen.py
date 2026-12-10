"""Bind one independently released V6 gamma_mu exact upper face independent screening array."""

import argparse
from collections import Counter
import csv
from pathlib import Path
from shutil import copyfile
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import calibrate_bootstrap as batch
from scan import ARCHIVES, Run, digest, read, write
import v6_postv7_runtime as worker
from v6_pair_array import locked
from v6_precision_followup import STATIC_FILES, archive_records, audit_observed, original_slots, utc
from v6_precision_pairs import precision
from v6_seven_fresh import preflight
from v6_sides import SOURCE
from v6_remaining_runtime import extended_prior


OUT = ARCHIVES / "20261206_v6_goal_gamma_mu_face_second_screen_01"
REPAIRS = ARCHIVES / "20261205_v6_seven_confirmation_01"
CLOSURE = ARCHIVES / "20261204_v6_precision_followup_01"
LABEL = "a18_gamma_mu_upper"
PARAMETER = "gamma_mu"
VALUE = 3.5
COORDINATE = 1.0
STAGE = 1
PRIOR = 0
NEW = 3199
TOTAL = PRIOR + NEW
ROOT_SEED = 2046120530
FIXTURE_ROOT = 2046120574


def stage_dir(directory=OUT):
    return worker.stage_dir(STAGE,directory)


def row_at(source,label):
    result, = [row for row in read(source) if row["anchor"]==label]
    return result


def archive_audit(run=None):
    """Rehash the exact face and distinct first planning collection and overlay."""
    from v6_goal_gamma_mu_face_screen import archive_audit as first_audit
    began = perf_counter()
    raw, slots, records, result = first_audit(run)
    first = ARCHIVES / "20261206_v6_goal_gamma_mu_face_screen_01/stages/stage_01"
    repair = ARCHIVES / "20261206_v6_goal_gamma_mu_face_recovery_01"
    for path in (first/"PLAN.sha256", first/"COLLECT.sha256", repair/"COLLECT.sha256"):
        batch.check_seal(path)
    assert digest(first/"COLLECT.sha256") == "d01146fd6e7940a06a4edb15a2a2114d5f82397b9cb2909edbb2f55e276d5796"
    assert digest(repair/"COLLECT.sha256") == "20e3b765e47b9b72879e0e5d970fea9e0576d832f6a64aa10447313782220a81"
    first_counts, = read(first/"anchor_results.tsv")
    corrected, = read(repair/"overlay_result.tsv")
    assert float(first_counts["observed_statistic"]) == result["observed_statistic"] == 2.035460464618609
    assert tuple(int(first_counts["fresh_"+k]) for k in ("total","exceedances","unresolved")) == (1599,89,22)
    assert tuple(int(corrected["fresh_"+k]) for k in ("total","exceedances","unresolved","unrun")) == (1599,91,1,0)
    candidates = read(repair/"candidate_manifest.tsv")
    repairs = read(repair/"pair_overlay.tsv")
    unknown = {r["replicate"]:r for r in read(first/"pair_dispositions.tsv") if r["result"]=="unresolved"}
    assert len(candidates) == len(repairs) == len(unknown) == 22
    assert {r["replicate"] for r in candidates} == set(unknown)
    for task, r in zip(candidates,repairs):
        assert task["replicate"] == r["replicate"]
        assert unknown[r["replicate"]]["seed"] == task["seed"] == r["seed"]
        seal = repair/"pairs"/f'task_{int(task["overlay_task_id"]):05d}'/"RECOVERY.sha256"
        batch.check_seal(seal)
        saved, = read(seal.parent/"overlay_result.tsv")
        assert saved == r and r["observations_generated"]=="False"
        assert r["arrays_sha256"]==task["arrays_sha256"]
    old_index = read(first/"indexed_seed_manifest.tsv")
    assert len(old_index)==1599
    for key in ("seed","state_sha256"):
        assert len({x[key] for x in old_index})==1599 and not {x[key] for x in slots}&{x[key] for x in old_index}
    result.update(first_screen_total=1599, first_screen_exceedances=91, first_screen_unknown=1,
                  first_screen_collection_sha256=digest(first/"COLLECT.sha256"),
                  first_screen_recovery_sha256=digest(repair/"COLLECT.sha256"),
                  elapsed_seconds=perf_counter()-began,timestamp_utc=utc())
    return raw,slots,records,result


def proof(approval):
    approval=Path(approval)
    assert approval.name=="APPROVAL.sha256"
    batch.check_seal(approval)
    entries={n:h for h,n in batch.seal(approval)}
    assert "release.tsv" in entries and all(Path(name).name==name for name in entries)
    row,=read(approval.parent/"release.tsv")
    assert all(row[key]=="True" for key in worker.GATES)
    assert (int(row["stage"]),row["phase"],row["parameter"],row["side"])==(STAGE,"Screening",PARAMETER,"Upper")
    assert (float(row["coordinate"]),row["target"],int(row["new_pairs"]))==(COORDINATE,"Retained",NEW)
    assert int(row["inherited"])==PRIOR and int(row["screening_pairs"])==NEW
    assert row["science_evidence_sha256"] in {h for n,h in entries.items() if n!="release.tsv"}
    assert row["science_evidence_sha256"] == "20c8fbbee0c01525e2c4ff28265844d709f3e54e366ed303b686e3a2cde5f7a3"
    return row,entries


def register_indexed(directory, old):
    """Reserve IDs and states from sharded V6 cohorts omitted by legacy registry names."""
    checked=set()
    for root in ARCHIVES.iterdir():
        if not root.is_dir() or "_v6_" not in root.name.lower() or root.resolve()==Path(directory).resolve():
            continue
        paths=(root/"indexed_seed_manifest.tsv",*root.glob("stages/stage_*/indexed_seed_manifest.tsv"))
        for path in paths:
            if not path.is_file() or path.resolve() in checked:
                continue
            checked.add(path.resolve())
            seal=path.parent/"PLAN.sha256"
            if not seal.is_file():
                raise RuntimeError(f"Reconcile the unsealed indexed seed registry at {path}")
            registered={n:h for h,n in batch.seal(seal)}
            assert digest(path)==registered[path.name]
            rows=read(path)
            assert rows and len(rows)==len({r["seed"] for r in rows})==len({r["state_sha256"] for r in rows})
            for row in rows:
                for key in ("seed","state_sha256"):
                    old[key].add(row[key])
    return len(checked)


def prepare(approval,directory=OUT,run=None):
    """Materialize original history and a disjoint fixed index only after release."""
    row,entries=proof(approval)
    approval=Path(approval)
    folder=stage_dir(directory)
    with locked(folder/".prepare.lock"):
        ready=folder/"PLAN.sha256"
        if ready.exists():
            batch.check_seal(ready)
            spec=verify(folder)
            assert spec["approval_sha256"]==digest(approval)
            return spec
        raw, slots, _, audit=archive_audit(run)
        old,manifests=worker.scan_history()
        indexed=register_indexed(directory,old)
        for item in slots:
            for key in ("seed","state_sha256"):
                old[key].add(item[key])
        anchor=folder/"anchor"
        anchor.mkdir(exist_ok=True)
        for file in STATIC_FILES:
            copyfile(raw/file,anchor/file)
        batch.write_seal(anchor/"FREEZE.sha256",[anchor/file for file in STATIC_FILES])
        observed=dict(stage=STAGE,phase="Screening",parameter=PARAMETER,side="Upper",
                      coordinate=COORDINATE,value=VALUE,target="Retained",inherited=PRIOR,fresh=NEW,
                      total=TOTAL,root_seed=ROOT_SEED,observed_statistic=audit["observed_statistic"],
                      runtime_sha256=digest(Path(worker.__file__)),adapter_sha256=digest(Path(__file__)),
                      approval_sha256=digest(approval),science_evidence_sha256=row["science_evidence_sha256"],
                      history_manifests=manifests,indexed_history_manifests=indexed,pilot_draws_inherited=0)
        observed["slot_width"]=worker.write_index(folder/"indexed_seed_manifest.tsv",observed,old)
        copied=folder/"approval"
        copied.mkdir(exist_ok=True)
        for file in (approval,*(approval.parent/name for name in entries)):
            copyfile(file,copied/file.name)
        batch.check_seal(copied/"APPROVAL.sha256")
        tables={"plan.tsv":[observed],"release_row.tsv":[row],"archive_audit.tsv":[audit],
                "planning_seed_manifest.tsv":slots}
        for file,items in tables.items():
            write(folder/file,items)
        batch.write_seal(ready,[folder/n for n in (*tables,"indexed_seed_manifest.tsv","anchor/FREEZE.sha256",
                                                   "approval/APPROVAL.sha256")])
        return observed


def verify(folder):
    spec=worker.verify_controls(folder)
    assert spec["adapter_sha256"]==digest(Path(__file__))
    assert (spec["parameter"],spec["phase"],spec["side"],spec["target"])==(PARAMETER,"Screening","Upper","Retained")
    assert (float(spec["coordinate"]),float(spec["value"]))==(COORDINATE,VALUE)
    assert tuple(int(spec[k]) for k in ("stage","inherited","fresh","total","root_seed","pilot_draws_inherited"))==(
        STAGE,PRIOR,NEW,TOTAL,ROOT_SEED,0)
    return spec


def array_options(directory=OUT):
    verify(stage_dir(directory))
    return ("--qos=xlarge", "--ntasks=1", "--cpus-per-task=1", "--time=04:00:00", f"--array=1-{NEW}")


def run_pair(directory=OUT):
    verify(stage_dir(directory))
    return worker.run_pair(STAGE,directory)


def collect(directory=OUT):
    verify(stage_dir(directory))
    return worker.collect(STAGE,directory)


def fixture():
    began=perf_counter()
    historic, n=worker.scan_history()
    indexed=register_indexed(Path("/non-production-fixture"),historic)
    with TemporaryDirectory(prefix="v6-gamma-face-second-screen-fixture-") as tmp:
        folder=Path(tmp)
        plan=dict(stage=STAGE,parameter=PARAMETER,fresh=NEW,inherited=PRIOR,root_seed=FIXTURE_ROOT)
        path=folder/"fixture_seed_index.tsv"
        plan["slot_width"]=worker.write_index(path,plan,historic)
        first=worker.read_index(path,plan,1)
        last=worker.read_index(path,plan,NEW)
        assert (int(first["replicate"]),int(last["replicate"]))==(PRIOR+1,TOTAL)
        states={i:dict(status="verified",statistic=0.) for i in range(1,PRIOR+1)}
        states[PRIOR+1]=dict(status="unresolved")
        result=precision(states,TOTAL,1.,PRIOR)
        assert result["pooled_total"]==TOTAL and result["fresh_total"]==NEW
        assert (result["fresh_unresolved"],result["fresh_unrun"])==(1,NEW-1)
        try:
            verify(folder)
        except RuntimeError:
            pass
        else:
            raise AssertionError("Unreleased array would start")
    return dict(status="Passed",synthetic_observations=0,optimizer_calls=0,indexed_existing_manifests=indexed,
                historical_manifests=n,fixture_fresh=NEW,planned_pooled=TOTAL,full_denominators_verified=True,
                elapsed_seconds=perf_counter()-began,timestamp_utc=utc())


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode",choices=("audit","fixture","prepare","array-options","pair","collect"))
    cli.add_argument("--directory",type=Path,default=OUT)
    cli.add_argument("--approval",type=Path)
    args=cli.parse_args()
    if args.mode in ("audit","fixture"):
        receipt=archive_audit()[-1] if args.mode=="audit" else fixture()
        out=csv.DictWriter(sys.stdout,fieldnames=tuple(receipt),delimiter="\t",lineterminator="\n")
        out.writeheader()
        out.writerow(receipt)
    elif args.mode=="prepare":
        print(prepare(args.approval,args.directory))
    elif args.mode=="array-options":
        print(" ".join(array_options(args.directory)))
    elif args.mode=="pair":
        run_pair(args.directory)
    else:
        print(collect(args.directory))

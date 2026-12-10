"""Bind one independently released V6 p_mis_base 0.8475 independent screening array."""

import argparse
from collections import Counter
import csv
from pathlib import Path
from shutil import copyfile
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import calibrate_bootstrap as batch
from scan import ARCHIVES, digest, read, write
import v6_postv7_runtime as worker
from v6_pair_array import locked
from v6_precision_followup import STATIC_FILES, utc
from v6_precision_pairs import precision


OUT = ARCHIVES / "20261206_v6_goal_p_mis_base_08475_R_second_screen_01"
PARAMETER = "p_mis_base"
VALUE = 0.0013641969639826112
COORDINATE = 0.8475
STAGE = 1
PRIOR = 0
NEW = 3199
TOTAL = PRIOR + NEW
ROOT_SEED = 2046120626
FIXTURE_ROOT = 2046120674


def stage_dir(directory=OUT):
    return worker.stage_dir(STAGE,directory)


def archive_audit(run=None):
    """Verify exact native inputs and the complete preceding same-draw planning overlay."""
    from v6_goal_p_mis_base_08475_screen import archive_audit as audit_native

    began = perf_counter()
    raw, result = audit_native(run)
    previous = ARCHIVES / "20261206_v6_goal_p_mis_base_08475_screen_recovery_01"
    batch.check_seal(previous / "COLLECT.sha256")
    assert digest(previous / "COLLECT.sha256") == "7b359e11f4368916bad54be6406fbd2fce33e568862849b698af081c43699750"
    row, = read(previous / "overlay_result.tsv")
    assert tuple(int(row[k]) for k in ("fresh_total","fresh_exceedances","fresh_unresolved","fresh_unrun","recovered")) == (3199,169,0,0,16)
    tasks = read(previous / "candidate_manifest.tsv")
    outcomes = read(previous / "pair_overlay.tsv")
    assert len(tasks) == len(outcomes) == 16
    for task, outcome in zip(tasks, outcomes):
        receipt = previous / "pairs" / f'task_{int(task["overlay_task_id"]):05d}' / "RECOVERY.sha256"
        batch.check_seal(receipt)
        saved, = read(receipt.parent / "overlay_result.tsv")
        assert saved == outcome and saved["seed"] == task["seed"]
        assert saved["status"] == "verified" and saved["observations_generated"] == "False"
        assert float(saved["statistic"]) < result["observed_statistic"]
    result.update(first_planning_overlay_sha256=digest(previous / "COLLECT.sha256"),
                  elapsed_seconds=perf_counter()-began, timestamp_utc=utc())
    return raw, result


def proof(approval):
    approval=Path(approval)
    assert approval.name=="APPROVAL.sha256"
    batch.check_seal(approval)
    entries={n:h for h,n in batch.seal(approval)}
    assert "release.tsv" in entries and all(Path(name).name==name for name in entries)
    row,=read(approval.parent/"release.tsv")
    assert all(row[key]=="True" for key in worker.GATES)
    assert (int(row["stage"]),row["phase"],row["parameter"],row["side"])==(STAGE,"Screening",PARAMETER,"Lower")
    assert (float(row["coordinate"]),row["target"],int(row["new_pairs"]))==(COORDINATE,"Retained",NEW)
    assert int(row["inherited"])==PRIOR and int(row["screening_pairs"])==NEW
    assert row["science_evidence_sha256"] in {h for n,h in entries.items() if n!="release.tsv"}
    assert row["science_evidence_sha256"] == "62bdc399093b118a2639b5fb1633d6c8e92526aa83481f1ec0c36f761a039480"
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
        raw, audit=archive_audit(run)
        old,manifests=worker.scan_history()
        indexed=register_indexed(directory,old)
        anchor=folder/"anchor"
        anchor.mkdir(exist_ok=True)
        for file in STATIC_FILES:
            copyfile(raw/file,anchor/file)
        batch.write_seal(anchor/"FREEZE.sha256",[anchor/file for file in STATIC_FILES])
        observed=dict(stage=STAGE,phase="Screening",parameter=PARAMETER,side="Lower",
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
        tables={"plan.tsv":[observed],"release_row.tsv":[row],"archive_audit.tsv":[audit]}
        for file,items in tables.items():
            write(folder/file,items)
        batch.write_seal(ready,[folder/n for n in (*tables,"indexed_seed_manifest.tsv","anchor/FREEZE.sha256",
                                                   "approval/APPROVAL.sha256")])
        return observed


def verify(folder):
    spec=worker.verify_controls(folder)
    assert spec["adapter_sha256"]==digest(Path(__file__))
    assert (spec["parameter"],spec["phase"],spec["side"],spec["target"])==(PARAMETER,"Screening","Lower","Retained")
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
    with TemporaryDirectory(prefix="v6-pmis08475-screen-fixture-") as tmp:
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

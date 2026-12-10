"""Bind one independently released V6 p_mis_base .8775 independent screening array."""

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
from v6_precision_followup import STATIC_FILES, audit_observed, utc
from v6_precision_pairs import precision
from v6_seven_fresh import preflight
from v6_sides import SOURCE


OUT = ARCHIVES / "20261206_v6_goal_p_mis_base_08775_R_screen_01"
GEOMETRY = ARCHIVES / "20261206_v6_goal_p_mis_base_08775_observed_retry_01/observed"
LABEL = "01_p_mis_base"
PARAMETER = "p_mis_base"
VALUE = .0017613520889799925
COORDINATE = .8775
STAGE = 1
PRIOR = 0
NEW = 3199
TOTAL = PRIOR + NEW
ROOT_SEED = 2046120632
FIXTURE_ROOT = 2046120668


def stage_dir(directory=OUT):
    return worker.stage_dir(STAGE,directory)


def archive_audit(run=None):
    """Independently replay the exact measured generator."""
    began = perf_counter()
    run = run or Run(SOURCE)
    preflight(run)
    first = ARCHIVES / "20261206_v6_goal_p_mis_base_08575_E_screen_01/stages/stage_01"
    first_seal = first / "COLLECT.sha256"
    batch.check_seal(first_seal)
    assert digest(first_seal) == "0ab91a8cf26e925139aaf557dec98fe592eefe2b490f11f43f67c5db22b96d0a"
    planning, = read(first / "anchor_results.tsv")
    assert planning["quality_pass"] == "True" and planning["endpoint_eligible"] == "False"
    assert float(planning["coordinate"]) == .8575 and float(planning["observed_statistic"]) == .5969745443767351
    assert tuple(int(planning[key]) for key in ("fresh_total","fresh_exceedances","fresh_unresolved","fresh_unrun")) == (3199,133,7,0)
    prior = ARCHIVES / "20261206_v6_goal_p_mis_base_0875_R_second_screen_recovery_01"
    seal = prior / "COLLECT.sha256"
    batch.check_seal(seal)
    assert digest(seal) == "99d6d670fe7766d60c3d7d140d52f914d5f76185fae969b341cb32ec9558dfba"
    result, = read(prior / "overlay_result.tsv")
    n,k,u,f = (int(result["fresh_" + field]) for field in ("total","exceedances","unresolved","unrun"))
    assert (n,k,u,f) == (3199,176,1,0) and k+u < 178
    exclusion = ARCHIVES / "20261206_v6_goal_p_mis_base_0845_96000_recovery_01"
    e_seal = exclusion / "COLLECT.sha256"
    batch.check_seal(e_seal)
    assert digest(e_seal) == "7f338fc50696158a6a9ccee3d6e1fb38b8266d11347d946bbb78259e3cb0da37"
    evidence, = read(exclusion / "overlay_result.tsv")
    assert evidence["fresh_decision"] == evidence["pooled_decision"] == "Excluded"
    assert evidence["raw_quality_pass"] == evidence["overlay_quality_pass"] == "True"
    assert (int(evidence["fresh_total"]), int(evidence["fresh_exceedances"]), int(evidence["fresh_unresolved"])) == (96000,4560,5)
    assert (int(evidence["pooled_total"]), int(evidence["pooled_exceedances"]), int(evidence["pooled_unresolved"])) == (105600,4997,6)
    assert 0 < COORDINATE - .8575 <= .020 + 1e-12
    original = ARCHIVES / "20261206_v6_goal_p_mis_base_08775_observed_01/observed"
    batch.check_seal(original / "EXECUTE.sha256")
    assert digest(original / "EXECUTE.sha256") == "d09aedb56afff17a4384bf4518e966e97646cca138eddda934d09c09d19f09ae"
    assert not (original / "01_p_mis_base/execution_started.tsv").exists()
    raw = GEOMETRY / LABEL
    batch.check_seal(GEOMETRY / "EXECUTE.sha256")
    batch.check_seal(GEOMETRY / "PLAN.sha256")
    batch.check_seal(GEOMETRY / "COLLECT.sha256")
    assert digest(GEOMETRY / "COLLECT.sha256") == "399bd85bb24ce77d6bd4be944528c75b98bfb127553199a2c7acc4bea1709a67"
    batch.check_seal(raw / "COMPLETE.sha256")
    batch.check_seal(raw / "FREEZE.sha256")
    measured, = read(raw / "observed_status.tsv")
    assert measured["status"] == "Verified" and measured["parameter"] == PARAMETER
    assert (float(measured["coordinate"]), int(measured["qualifying_starts"])) == (COORDINATE, 3)
    assert abs(run.conf.target_coordinate(PARAMETER, VALUE) - COORDINATE) < 1e-12
    native = audit_observed(raw, run, PARAMETER, VALUE)
    observed = float(native["observed_statistic"])
    assert observed == float(measured["observed_statistic"]) == .554071604834462
    result = dict(parameter=PARAMETER, coordinate=COORDINATE, value=VALUE, observed_statistic=observed,
                  observed_packet=str(raw.relative_to(ARCHIVES)),
                  observed_seal_sha256=digest(raw / "FREEZE.sha256"),
                  observed_status_sha256=digest(raw / "observed_status.tsv"),
                  observed_qualified_starts=native["starts"], inherited_pairs=0, excluded_flank_collection_sha256=digest(e_seal), retained_flank_hold_sha256=digest(seal),
                  elapsed_seconds=perf_counter() - began, timestamp_utc=utc(), status="Verified read-only")
    result['first_excluded_planning_collection_sha256'] = digest(first_seal)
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
    assert row["science_evidence_sha256"] == "aa834b933353c79570f8beb7861edaa4fb0da0519cd5178063bd207c50cb3d70"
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

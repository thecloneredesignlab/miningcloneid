"""Bind one independently released V6 k_o_mis .245 independent screening array."""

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


OUT = ARCHIVES / "20261206_v6_goal_k_o_mis_0245_screen_01"
GEOMETRY = ARCHIVES / "20261205_v6_reuse_first_01/observed"
LABEL = "04_k_o_mis"
PARAMETER = "k_o_mis"
VALUE = 6.438020406633007e-05
COORDINATE = .245
STAGE = 1
PRIOR = 0
NEW = 1599
TOTAL = PRIOR + NEW
ROOT_SEED = 2046120531
FIXTURE_ROOT = 2046120573


def stage_dir(directory=OUT):
    return worker.stage_dir(STAGE,directory)


def archive_audit(run=None, *, require_predecessor=True):
    """Independently replay the measured exact measured generator."""
    began = perf_counter()
    run = run or Run(SOURCE)
    preflight(run)
    raw = GEOMETRY / LABEL
    batch.check_seal(GEOMETRY / "EXECUTE.sha256")
    batch.check_seal(GEOMETRY / "PLAN.sha256")
    batch.check_seal(raw / "FREEZE.sha256")
    assert digest(raw / "FREEZE.sha256") == "c464bb40a7cfe66691f795313b63c2c9b17aba5df2918ead59dfa3393f799569"
    measured, = read(raw / "observed_status.tsv")
    assert measured["status"] == "Verified" and measured["parameter"] == PARAMETER
    assert (float(measured["coordinate"]), int(measured["qualifying_starts"])) == (COORDINATE, 2)
    assert abs(run.conf.target_coordinate(PARAMETER, VALUE) - COORDINATE) < 1e-12
    native = audit_observed(raw, run, PARAMETER, VALUE)
    observed = float(native["observed_statistic"])
    assert observed == float(measured["observed_statistic"]) == 2.0406872258863586
    predecessor_sha = ""
    if require_predecessor:
        prior = ARCHIVES / "20261206_v6_goal_k_o_mis_0225_recovery_01"
        seal = prior / "COLLECT.sha256"
        batch.check_seal(seal)
        prior_counts, = read(prior/"overlay_result.tsv")
        assert tuple(int(prior_counts[k]) for k in ("fresh_total","fresh_exceedances","fresh_unresolved",
                                                   "fresh_unrun","recovered","new_exceedances")) == (1599,89,0,0,21,2)
        candidates = read(prior / "candidate_manifest.tsv")
        repairs = read(prior / "pair_overlay.tsv")
        assert len(candidates) == len(repairs) == 21
        for task, r in zip(candidates,repairs):
            assert r["replicate"] == task["replicate"] and r["seed"] == task["seed"]
            received = prior/"pairs"/f'task_{int(task["overlay_task_id"]):05d}'/"RECOVERY.sha256"
            batch.check_seal(received)
            saved, = read(received.parent/"overlay_result.tsv")
            assert saved == r and r["status"]=="verified" and r["observations_generated"]=="False"
        assert {int(r["replicate"]) for r in repairs if float(r["statistic"])>=1.8035305612920638} == {982,1507}
        predecessor_sha = digest(seal)
    result = dict(parameter=PARAMETER, coordinate=COORDINATE, value=VALUE, observed_statistic=observed,
                  observed_packet=str(raw.relative_to(ARCHIVES)),
                  observed_seal_sha256=digest(raw / "FREEZE.sha256"),
                  observed_status_sha256=digest(raw / "observed_status.tsv"),
                  observed_qualified_starts=native["starts"], inherited_pairs=0, predecessor_sha256=predecessor_sha,
                  elapsed_seconds=perf_counter() - began, timestamp_utc=utc(), status="Verified read-only")
    return raw, result


def proof(approval):
    approval=Path(approval)
    assert approval.name=="APPROVAL.sha256"
    batch.check_seal(approval)
    entries={n:h for h,n in batch.seal(approval)}
    assert "release.tsv" in entries and all(Path(name).name==name for name in entries)
    row,=read(approval.parent/"release.tsv")
    assert all(row[key]=="True" for key in worker.GATES)
    assert (int(row["stage"]),row["phase"],row["parameter"],row["side"])==(STAGE,"Screening",PARAMETER,"Upper")
    assert (float(row["coordinate"]),row["target"],int(row["new_pairs"]))==(COORDINATE,"Excluded",NEW)
    assert int(row["inherited"])==PRIOR and int(row["screening_pairs"])==NEW
    assert row["science_evidence_sha256"] in {h for n,h in entries.items() if n!="release.tsv"}
    assert row["science_evidence_sha256"] == "8a204512ec06f19a1400db974d379d6870ba5080b033a8ac79955af4428e5502"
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
        observed=dict(stage=STAGE,phase="Screening",parameter=PARAMETER,side="Upper",
                      coordinate=COORDINATE,value=VALUE,target="Excluded",inherited=PRIOR,fresh=NEW,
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
    assert (spec["parameter"],spec["phase"],spec["side"],spec["target"])==(PARAMETER,"Screening","Upper","Excluded")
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
    with TemporaryDirectory(prefix="v6-ko0245-screen-fixture-") as tmp:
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
    cli.add_argument("mode",choices=("audit","audit-source","fixture","prepare","array-options","pair","collect"))
    cli.add_argument("--directory",type=Path,default=OUT)
    cli.add_argument("--approval",type=Path)
    args=cli.parse_args()
    if args.mode in ("audit","audit-source","fixture"):
        receipt=fixture() if args.mode=="fixture" else archive_audit(require_predecessor=args.mode=="audit")[-1]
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

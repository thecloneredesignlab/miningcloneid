"""Bind one independently released V6 buffer_smax .885 independent confirmation array."""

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


OUT = ARCHIVES / "20261206_v6_goal_buffer_smax_0885_24000_01"
SCREEN = ARCHIVES / "20261206_v6_goal_buffer_smax_0885_screen_01" / "stages/stage_01"
ROUND = ARCHIVES / "20261204_v6_endpoint_confirmation_01" / "rounds"
LABEL = "buffer_smax_0865"
PARAMETER = "buffer_smax"
VALUE = .885
COORDINATE = .885
STAGE = 1
PRIOR = 0
NEW = 24000
TOTAL = PRIOR + NEW
ROOT_SEED = 2046120605
FIXTURE_ROOT = 2046120695


def stage_dir(directory=OUT):
    return worker.stage_dir(STAGE,directory)


def row_at(source,label):
    result, = [row for row in read(source) if row["anchor"]==label]
    return result


def archive_audit(run=None):
    """Replay native measured values and authenticate both independent planning gates."""
    began=perf_counter()
    from v6_goal_buffer_smax_0885_screen import archive_audit as audit_native
    raw, result = audit_native(run)
    assert result["observed_statistic"] == 2.415066971793749 and int(result["observed_qualified_starts"])==3
    for seal in (SCREEN / "PLAN.sha256", SCREEN / "COLLECT.sha256"):
        batch.check_seal(seal)
    assert digest(SCREEN / "COLLECT.sha256") == "cdf17c81e63e5f3fb6bdf3dcaf2a74ce3193f1c7b51184703fc27d9c7937fdd5"
    report, = read(SCREEN / "anchor_results.tsv")
    assert report["parameter"] == PARAMETER and report["side"] == "Upper"
    assert float(report["coordinate"]) == COORDINATE and float(report["value"]) == VALUE
    assert float(report["observed_statistic"]) == result["observed_statistic"]
    assert report["quality_pass"] == "True" and report["endpoint_eligible"] == "False"
    assert tuple(int(report[key]) for key in ("fresh_total", "fresh_exceedances", "fresh_unresolved", "fresh_unrun", "inherited")) == (3199,133,22,0,0)
    prior_index = read(SCREEN / "indexed_seed_manifest.tsv")
    assert len(prior_index) == len({r["seed"] for r in prior_index}) == len({r["state_sha256"] for r in prior_index}) == 3199
    repair = ARCHIVES / "20261206_v6_goal_buffer_smax_0885_screen_recovery_01"
    batch.check_seal(repair / "COLLECT.sha256")
    assert digest(repair / "COLLECT.sha256") == "10ae3deebbec633cc7d31352d7e9fb33b420a71f0b0bee0ef3c17634cd39b52e"
    corrected, = read(repair / "overlay_result.tsv")
    assert tuple(int(corrected[key]) for key in ("fresh_total", "fresh_exceedances", "fresh_unresolved", "fresh_unrun", "recovered")) == (3199,134,0,0,22)
    candidates = read(repair / "candidate_manifest.tsv")
    outcomes = read(repair / "pair_overlay.tsv")
    assert len(candidates) == len(outcomes) == 22
    for task,outcome in zip(candidates,outcomes):
        assert (task["seed"], task["replicate"]) == (outcome["seed"], outcome["replicate"])
        folder = repair / "pairs" / f'task_{int(task["overlay_task_id"]):05d}'
        batch.check_seal(folder / "RECOVERY.sha256")
        saved, = read(folder / "overlay_result.tsv")
        assert saved == outcome and saved["status"] == "verified" and saved["observations_generated"] == "False"
    result.update(planning_repair_sha256=digest(repair / "COLLECT.sha256"), planning_collection_sha256=digest(SCREEN / "COLLECT.sha256"), inherited_confirmatory_pairs=0,
                  inherited_screen_pairs=0, elapsed_seconds=perf_counter()-began, timestamp_utc=utc())
    return raw, [], [], result


def proof(approval):
    approval=Path(approval)
    assert approval.name=="APPROVAL.sha256"
    batch.check_seal(approval)
    entries={n:h for h,n in batch.seal(approval)}
    assert "release.tsv" in entries and all(Path(name).name==name for name in entries)
    row,=read(approval.parent/"release.tsv")
    assert all(row[key]=="True" for key in worker.GATES)
    assert (int(row["stage"]),row["phase"],row["parameter"],row["side"])==(STAGE,"Confirmation",PARAMETER,"Upper")
    assert (float(row["coordinate"]),row["target"],int(row["new_pairs"]))==(COORDINATE,"Excluded",NEW)
    assert int(row["inherited"])==PRIOR and int(row["screening_pairs"])==0
    assert row["science_evidence_sha256"] in {h for n,h in entries.items() if n!="release.tsv"}
    assert row["science_evidence_sha256"] == "2210393b31b341bd8f5cb993ae5364ffd4f23e3eaa6b241aefee8969a599aaf0"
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
        raw, slots, records, audit=archive_audit(run)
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
        observed=dict(stage=STAGE,phase="Confirmation",parameter=PARAMETER,side="Upper",
                      coordinate=COORDINATE,value=VALUE,target="Excluded",inherited=PRIOR,fresh=NEW,
                      total=TOTAL,root_seed=ROOT_SEED,seed_block=worker.SEED_BLOCK,observed_statistic=audit["observed_statistic"],
                      runtime_sha256=digest(Path(worker.__file__)),adapter_sha256=digest(Path(__file__)),
                      approval_sha256=digest(approval),science_evidence_sha256=row["science_evidence_sha256"],
                      history_manifests=manifests,indexed_history_manifests=indexed,pilot_draws_inherited=0)
        observed["slot_width"]=worker.write_index(folder/"indexed_seed_manifest.tsv",observed,old)
        copied=folder/"approval"
        copied.mkdir(exist_ok=True)
        for file in (approval,*(approval.parent/name for name in entries)):
            copyfile(file,copied/file.name)
        batch.check_seal(copied/"APPROVAL.sha256")
        assert not records and not slots
        tables={"plan.tsv":[observed],"release_row.tsv":[row],"archive_audit.tsv":[audit]}
        for file,items in tables.items():
            write(folder/file,items)
        batch.write_seal(ready,[folder/n for n in (*tables,"indexed_seed_manifest.tsv","anchor/FREEZE.sha256",
                                                   "approval/APPROVAL.sha256")])
        return observed


def verify(folder):
    spec=worker.verify_controls(folder)
    assert spec["adapter_sha256"]==digest(Path(__file__))
    assert int(spec["seed_block"]) == worker.SEED_BLOCK == 40000
    assert (spec["parameter"],spec["phase"],spec["side"],spec["target"])==(PARAMETER,"Confirmation","Upper","Excluded")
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
    archive_audit()
    historic, n=worker.scan_history()
    indexed=register_indexed(Path("/non-production-fixture"),historic)
    with TemporaryDirectory(prefix="v6-buffer0885-formal-4600-fixture-") as tmp:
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
        for cohort,limit in (("fresh",1277),("pooled",1268)):
            for offset in (-1,0):
                k=limit+offset
                states={i:dict(status="verified",statistic=float(i<=k)) for i in range(1,TOTAL+1)}
                assert precision(states,TOTAL,1.,PRIOR)[cohort+"_decision"] == ("Retained" if offset==0 else "Inconclusive")
        for cohort,limit in (("fresh",1124),("pooled",1133)):
            for offset in (0,1):
                k=limit+offset
                states={i:dict(status="verified",statistic=float(i<=k)) for i in range(1,TOTAL+1)}
                assert precision(states,TOTAL,1.,PRIOR)[cohort+"_decision"] == ("Excluded" if offset==0 else "Inconclusive")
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
    worker.SEED_BLOCK=40000
    if args.mode in ("audit","fixture"):
        receipt=fixture() if args.mode=="fixture" else archive_audit()[-1]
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

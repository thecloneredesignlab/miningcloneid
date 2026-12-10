"""Bind one independently released V6 p_mis_base .87 independent confirmation array."""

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


OUT = ARCHIVES / "20261206_v6_goal_p_mis_base_087_4600_01"
SCREEN = ARCHIVES / "20261206_v6_goal_p_mis_base_087_screen_01" / "stages/stage_01"
RECOVERY = ARCHIVES / "20261206_v6_goal_p_mis_base_087_recovery_01/recovery/stage_01"
ROUND = ARCHIVES / "20261204_v6_endpoint_confirmation_01" / "rounds"
LABEL = "p_mis_base_lower"
PARAMETER = "p_mis_base"
VALUE = 0.0016523570728737298
COORDINATE = .87
STAGE = 1
PRIOR = 199
NEW = 4600
TOTAL = PRIOR + NEW
ROOT_SEED = 2046120524
FIXTURE_ROOT = 2046120580


def stage_dir(directory=OUT):
    return worker.stage_dir(STAGE,directory)


def row_at(source,label):
    result, = [row for row in read(source) if row["anchor"]==label]
    return result


def archive_audit(run=None, *, require_screen=True):
    """Replay the exact measured anchor and overlay only original replicate 91."""
    began = perf_counter()
    run = run or Run(SOURCE)
    preflight(run)
    raw = ROUND / "round_006/anchors" / LABEL
    batch.check_seal(raw / "FREEZE.sha256")
    assert abs(run.conf.target_coordinate(PARAMETER, VALUE) - COORDINATE) < 1e-12
    native = audit_observed(raw, run, PARAMETER, VALUE)
    observed = float(native["observed_statistic"])
    old = row_at(raw.parents[1] / "anchor_results.tsv", LABEL)
    assert observed == float(old["observed_statistic"]) == .5711048119183033
    assert float(old["fixed_value"]) == VALUE
    slots = original_slots(raw, PARAMETER)
    records = archive_records(raw, PARAMETER, slots)
    assert len(slots) == len(records) == PRIOR
    assert len({r["seed"] for r in slots}) == len({r["state_sha256"] for r in slots}) == PRIOR
    indexed = {int(r["replicate"]): r for r in records}
    historical = precision(indexed, PRIOR, observed, 0)
    assert tuple(historical["pooled_" + k] for k in ("verified", "exceedances", "unresolved", "unrun")) == (198,8,1,0)
    assert {i for i,r in indexed.items() if r["status"] != "verified"} == {91}
    seal = RECOVERY / "COLLECT.sha256"
    batch.check_seal(seal)
    assert digest(seal) == "b4d5a7f3afa6374221048032a8c0786cdd421d3808ddab989af52e696c5e9705"
    receipt = RECOVERY / "pairs/task_01/RECOVERY.sha256"
    batch.check_seal(receipt)
    repair, = read(RECOVERY / "recovery_results.tsv")
    native_repair, = read(receipt.parent / "recovery_result.tsv")
    assert repair == native_repair
    source = indexed[91]
    assert (repair["replicate"], repair["cohort"], repair["arm"], repair["status"], repair["exceedance"]) == (
        "91","Original","restricted","verified","False")
    assert repair["seed"] == source["seed"] == slots[90]["seed"]
    assert repair["state_sha256"] == slots[90]["state_sha256"]
    assert repair["arrays_sha256"] == source["observations_sha256"]
    assert repair["inactive_arm_preserved"] == "True" and repair["generated_data"] == "False"
    assert float(repair["statistic"]) == .054345694072708284 < observed
    indexed[91] = dict(source, status="verified", statistic=repair["statistic"], reason="")
    historical = precision(indexed, PRIOR, observed, 0)
    assert tuple(historical["pooled_" + k] for k in ("verified", "exceedances", "unresolved", "unrun")) == (199,8,0,0)
    collection = ""
    if require_screen:
        batch.check_seal(SCREEN / "COLLECT.sha256")
        batch.check_seal(SCREEN / "PLAN.sha256")
        screen, = read(SCREEN / "anchor_results.tsv")
        assert screen["parameter"] == PARAMETER and float(screen["coordinate"]) == COORDINATE
        assert float(screen["observed_statistic"]) == observed
        assert screen["quality_pass"] == "True" and screen["endpoint_eligible"] == "False"
        assert tuple(int(screen[k]) for k in ("fresh_total","inherited","fresh_exceedances","fresh_unresolved","fresh_unrun")) == (1599,0,102,10,0)
        manifest = read(SCREEN / "indexed_seed_manifest.tsv")
        assert len(manifest) == 1599
        for key in ("seed","state_sha256"):
            assert len({r[key] for r in manifest}) == 1599 and not {r[key] for r in slots} & {r[key] for r in manifest}
        collection = digest(SCREEN / "COLLECT.sha256")
    result = dict(parameter=PARAMETER, coordinate=COORDINATE, value=VALUE, observed_statistic=observed,
                  observed_packet=str(raw.relative_to(ARCHIVES)), observed_seal_sha256=digest(raw / "FREEZE.sha256"),
                  observed_qualified_starts=native["starts"], original_seed_manifest_sha256=digest(raw / "seed_manifest.tsv"),
                  original_exceedances=8, original_unknown=0, inherited_confirmatory_pairs=PRIOR, inherited_screen_pairs=0,
                  original_091_collection_sha256=digest(seal), original_091_recovery_sha256=digest(receipt),
                  planning_collection_sha256=collection, elapsed_seconds=perf_counter()-began,
                  timestamp_utc=utc(), status="Verified read-only")
    return raw, slots, [indexed[i] for i in range(1, PRIOR+1)], result


def proof(approval):
    approval=Path(approval)
    assert approval.name=="APPROVAL.sha256"
    batch.check_seal(approval)
    entries={n:h for h,n in batch.seal(approval)}
    assert "release.tsv" in entries and all(Path(name).name==name for name in entries)
    row,=read(approval.parent/"release.tsv")
    assert all(row[key]=="True" for key in worker.GATES)
    assert (int(row["stage"]),row["phase"],row["parameter"],row["side"])==(STAGE,"Confirmation",PARAMETER,"Lower")
    assert (float(row["coordinate"]),row["target"],int(row["new_pairs"]))==(COORDINATE,"Retained",NEW)
    assert int(row["inherited"])==PRIOR and int(row["screening_pairs"])==0
    assert row["science_evidence_sha256"] in {h for n,h in entries.items() if n!="release.tsv"}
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
        observed=dict(stage=STAGE,phase="Confirmation",parameter=PARAMETER,side="Lower",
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
                "prior_seed_manifest.tsv":slots,"prior_pairs.tsv":records}
        for file,items in tables.items():
            write(folder/file,items)
        batch.write_seal(ready,[folder/n for n in (*tables,"indexed_seed_manifest.tsv","anchor/FREEZE.sha256",
                                                   "approval/APPROVAL.sha256")])
        return observed


def verify(folder):
    spec=worker.verify_controls(folder)
    assert spec["adapter_sha256"]==digest(Path(__file__))
    assert (spec["parameter"],spec["phase"],spec["side"],spec["target"])==(PARAMETER,"Confirmation","Lower","Retained")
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
    archive_audit(require_screen=False)
    historic, n=worker.scan_history()
    indexed=register_indexed(Path("/non-production-fixture"),historic)
    with TemporaryDirectory(prefix="v6-pmis087-formal-4600-fixture-") as tmp:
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
        for k, want in ((264, "Inconclusive"), (265, "Retained")):
            states = {i: dict(status="verified", statistic=float(i <= 8 or PRIOR < i <= PRIOR + k))
                      for i in range(1, TOTAL + 1)}
            test = precision(states, TOTAL, 1., PRIOR)
            assert test["fresh_decision"] == want and test["pooled_decision"] == "Retained"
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
        receipt=fixture() if args.mode=="fixture" else archive_audit(require_screen=args.mode=="audit")[-1]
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

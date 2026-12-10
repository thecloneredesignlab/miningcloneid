"""Bind one independently released V6 buffer_smax .87 confirmation array."""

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
from v6_pair_array import locked, pair_dir
from v6_precision_followup import STATIC_FILES, archive_records, audit_observed, original_slots, utc
from v6_precision_pairs import precision
from v6_seven_fresh import preflight
from v6_sides import SOURCE


OUT = ARCHIVES / "20261206_v6_goal_buffer_smax_087_96000_01"
OLD = ARCHIVES / "20261205_v6_endpoint_routes_01"
STAGE23 = OLD / "stages/stage_23"
OVERLAY = ARCHIVES / "20261205_v6_v7_reference_01/recovery/stage_01"
OUTER = ARCHIVES / "20261206_v6_goal_buffer_smax_089_6400_overlay_01"
ROUND = ARCHIVES / "20261204_v6_endpoint_confirmation_01" / "rounds"
LABEL = "a23_buffer_smax_upper"
PARAMETER = "buffer_smax"
VALUE = .87
COORDINATE = .87
STAGE = 1
PRIOR = 6599
NEW = 96000
TOTAL = PRIOR + NEW
ROOT_SEED = 2046120528
FIXTURE_ROOT = 2046120576
# Six digit records are required because the fixed pooled index reaches 102599.
# Set these only in this CLI, leaving previously released studies' physical readers unchanged.
SEED_BLOCK = 200000


def slot_line(index, slot):
    return (f'{index:06d}\t{int(slot["replicate"]):06d}\t{slot["seed"]}\t{slot["state_sha256"]}\n').encode()


def stage_dir(directory=OUT):
    return worker.stage_dir(STAGE,directory)


def row_at(source,label):
    result, = [row for row in read(source) if row["anchor"]==label]
    return result


def archive_audit(run=None):
    """Replay native .87 in the fixed measured input and authenticate 85 same-draw overlays."""
    began = perf_counter()
    run = run or Run(SOURCE)
    preflight(run)
    raw = ROUND / "round_008/anchors/buffer_smax_upper"
    anchor = OLD / "anchors" / LABEL
    for sealed in (OLD/"FINAL.sha256",raw/"FREEZE.sha256",anchor/"FREEZE.sha256",STAGE23/"PLAN.sha256",
                   STAGE23/"COLLECT.sha256",OVERLAY/"PLAN.sha256",OVERLAY/"COLLECT.sha256",OUTER/"COLLECT.sha256"):
        batch.check_seal(sealed)
    assert digest(OUTER / "COLLECT.sha256") == "db70b481c00d89658bef1c3217d68c519abd0f2e2a965a04e71e375756ee0144"
    outer, = read(OUTER / "overlay_result.tsv")
    assert outer["fresh_decision"] == outer["pooled_decision"] == "Excluded"
    assert all(digest(raw/f) == digest(anchor/f) for f in STATIC_FILES)
    assert abs(run.conf.target_coordinate(PARAMETER, VALUE) - COORDINATE) < 1e-12
    native = audit_observed(raw,run,PARAMETER,VALUE)
    observed = float(native["observed_statistic"])
    history, = read(STAGE23 / "anchor_results.tsv")
    assert observed == float(history["observed_statistic"]) == 2.20070427867995
    assert history["phase"] == "Confirmation" and history["packet"] == str(raw.relative_to(ARCHIVES))
    assert history["input_sha256"] == digest(anchor/"FREEZE.sha256")
    assert (int(history["inherited_slots"]), int(history["fresh_total"]), int(history["fresh_exceedances"]),
            int(history["fresh_unresolved"]), int(history["fresh_unrun"])) == (199,6400,344,85,0)
    charge, = read(STAGE23 / "accounting.tsv")
    assert charge["quality_pass"] == "True"
    slots = read(anchor / "seed_manifest.tsv")
    original = original_slots(raw, PARAMETER)
    original_records = archive_records(raw, PARAMETER, original)
    assert slots[:199] == original and original_records == read(anchor/"prior_pairs.tsv")
    assert len(slots) == len({r["seed"] for r in slots}) == len({r["state_sha256"] for r in slots}) == PRIOR
    indexed = {int(r["replicate"]):r for r in original_records}
    rows = read(STAGE23 / "pair_dispositions.tsv")
    assert len(rows) == 6400
    for i, (slot, disp) in enumerate(zip(slots[199:], rows),200):
        assert int(slot["replicate"]) == int(disp["replicate"]) == i
        assert slot["seed"] == disp["seed"] and batch.state_hash(batch.entropy(slot)) == slot["state_sha256"]
        receipt = pair_dir(anchor, PARAMETER, i)
        pair, = read(receipt / "pair.tsv")
        batch.pair_receipt(anchor,pair)
        assert pair["status"] == disp["result"] and pair["seed"] == slot["seed"] and float(pair["fixed_value"]) == VALUE
        indexed[i] = pair
    overlay_rows = [r for r in read(OVERLAY/"recovery_results.tsv") if r["source_anchor"] == LABEL]
    tasks = {int(r["replicate"]):r for r in read(OVERLAY/"task_manifest.tsv") if r["source_anchor"]==LABEL}
    unknown = {i for i,r in indexed.items() if i>199 and r["status"]!="verified"}
    assert len(overlay_rows)==len(tasks)==len(unknown)==85
    assert {int(r["replicate"]) for r in overlay_rows}==set(tasks)==unknown
    for r in overlay_rows:
        i = int(r["replicate"])
        task, prior = tasks[i], indexed[i]
        assert r["seed"] == task["seed"] == prior["seed"] == slots[i-1]["seed"]
        assert task["rng_state_sha256"] == slots[i-1]["state_sha256"]
        assert r["observations_sha256"] == task["source_arrays_sha256"] == prior["observations_sha256"]
        original_receipt = pair_dir(anchor,PARAMETER,i)
        assert digest(original_receipt/"pair.tsv") == task["source_pair_tsv_sha256"]
        overlay = pair_dir(OVERLAY / LABEL, PARAMETER, i)
        batch.check_seal(overlay/"V7_RECOVERY.sha256")
        saved, = read(overlay/"v7_pair.tsv")
        assert saved["seed"] == r["seed"] and saved["status"] == "verified" and saved["statistic"] == r["statistic"]
        assert digest(overlay/"observations.tsv") == r["file_sha256"] == task["source_observations_sha256"]
        assert (r["old_status"],r["new_status"]) == ("unresolved","verified")
        assert 0 <= float(r["statistic"])
        indexed[i] = dict(prior,status="verified",statistic=r["statistic"],reason="")
    totals = precision(indexed, PRIOR, observed, 199)
    assert tuple(totals["pooled_"+k] for k in ("total","verified","exceedances","unresolved","unrun"))==(6599,6598,358,1,0)
    assert tuple(totals["fresh_"+k] for k in ("total","verified","exceedances","unresolved","unrun"))==(6400,6400,348,0,0)
    result = dict(parameter=PARAMETER, coordinate=COORDINATE, value=VALUE, observed_statistic=observed,
                  observed_packet=str(raw.relative_to(ARCHIVES)), observed_seal_sha256=digest(raw/"FREEZE.sha256"),
                  observed_qualified_starts=native["starts"], prior_stage_sha256=digest(STAGE23/"COLLECT.sha256"),
                  verified_original_recoveries=85, prior_recovery_sha256=digest(OVERLAY/"COLLECT.sha256"),
                  outer_exclusion_sha256=digest(OUTER/"COLLECT.sha256"), original_exceedances=10, original_unknown=1,
                  earlier_formal_exceedances=348, earlier_formal_unknown=0, prior_total=6599,
                  prior_exceedances=358, prior_unknown=1, pilot_inherited=0,
                  elapsed_seconds=perf_counter()-began, timestamp_utc=utc(), status="Verified read-only")
    return raw, slots, [indexed[i] for i in range(1,PRIOR+1)], result


def proof(approval):
    approval=Path(approval)
    assert approval.name=="APPROVAL.sha256"
    batch.check_seal(approval)
    entries={n:h for h,n in batch.seal(approval)}
    assert "release.tsv" in entries and all(Path(name).name==name for name in entries)
    row,=read(approval.parent/"release.tsv")
    assert all(row[key]=="True" for key in worker.GATES)
    assert (int(row["stage"]),row["phase"],row["parameter"],row["side"])==(STAGE,"Confirmation",PARAMETER,"Upper")
    assert (float(row["coordinate"]),row["target"],int(row["new_pairs"]))==(COORDINATE,"Retained",NEW)
    assert int(row["inherited"])==PRIOR and int(row["screening_pairs"])==0
    assert row["science_evidence_sha256"] in {h for n,h in entries.items() if n!="release.tsv"}
    assert row["science_evidence_sha256"] == "81703fb8d997f653b08e07a7b2100f7e5dab9c5a8d40c04e6e4d459bca39d757"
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
                      coordinate=COORDINATE,value=VALUE,target="Retained",inherited=PRIOR,fresh=NEW,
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
    assert int(spec["seed_block"])==worker.SEED_BLOCK
    assert (spec["parameter"],spec["phase"],spec["side"],spec["target"])==(PARAMETER,"Confirmation","Upper","Retained")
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
    with TemporaryDirectory(prefix="v6-buffer087-96000-fixture-") as tmp:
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
        edge = 100000 - PRIOR
        before = worker.read_index(path,plan,edge-1)
        after = worker.read_index(path,plan,edge)
        assert (int(before["replicate"]),int(after["replicate"])) == (99999,100000)
        lines = path.read_bytes().splitlines(keepends=True)
        assert len(lines) == NEW+1 and all(len(line)==plan["slot_width"] for line in lines[1:])
        assert (NEW - 1) // worker.SHARD == 374
        thresholds = {}
        for cohort, limit in (("fresh",4953),("pooled",5268)):
            for difference in (-1,0):
                k = limit + difference if cohort=="fresh" else limit+difference-358
                sample = {i:dict(status="verified",statistic=float(i<=358 or PRIOR<i<=PRIOR+k)) for i in range(1,TOTAL+1)}
                sample[PRIOR] = dict(status="unresolved")
                assert precision(sample,TOTAL,1.,PRIOR)[cohort+"_decision"] == ("Retained" if difference==0 else "Inconclusive")
            thresholds[cohort+"_retained_minimum"]=limit
        for cohort, limit in (("fresh",4648),("pooled",4993)):
            for difference in (0,1):
                k = limit+difference if cohort=="fresh" else limit+difference-359
                sample = {i:dict(status="verified",statistic=float(i<=358 or PRIOR<i<=PRIOR+k)) for i in range(1,TOTAL+1)}
                sample[PRIOR] = dict(status="unresolved")
                assert precision(sample,TOTAL,1.,PRIOR)[cohort+"_decision"] == ("Excluded" if difference==0 else "Inconclusive")
            thresholds[cohort+"_excluded_maximum"]=limit
        try:
            verify(folder)
        except RuntimeError:
            pass
        else:
            raise AssertionError("Unreleased array would start")
    return dict(status="Passed",synthetic_observations=0,optimizer_calls=0,indexed_existing_manifests=indexed,
                historical_manifests=n,fixture_fresh=NEW,planned_pooled=TOTAL,full_denominators_verified=True,
                elapsed_seconds=perf_counter()-began,timestamp_utc=utc(),
                seed_block=worker.SEED_BLOCK, shards=(NEW-1)//worker.SHARD+1, **thresholds)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode",choices=("audit","fixture","prepare","array-options","pair","collect"))
    cli.add_argument("--directory",type=Path,default=OUT)
    cli.add_argument("--approval",type=Path)
    args=cli.parse_args()
    worker.SEED_BLOCK=SEED_BLOCK
    worker.slot_line=slot_line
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

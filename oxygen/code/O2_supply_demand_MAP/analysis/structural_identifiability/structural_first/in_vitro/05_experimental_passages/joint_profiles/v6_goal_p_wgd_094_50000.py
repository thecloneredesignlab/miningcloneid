"""Bind one independently released V6 p_wgd .94 confirmation array."""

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


OUT = ARCHIVES / "20261205_v6_goal_p_wgd_094_50000_01"
SCREEN = ARCHIVES / "20261205_v6_goal_p_wgd_094_companion_01" / "stages/stage_01"
OTHER_SCREEN = ARCHIVES / "20261205_v6_goal_p_wgd_094_screen_01" / "stages/stage_01"
ROUND = ARCHIVES / "20261204_v6_endpoint_confirmation_01" / "rounds"
LABEL = "p_wgd_upper_08"
PARAMETER = "p_wgd"
VALUE = 0.0007585775750291835
COORDINATE = .94
STAGE = 1
PRIOR = 199
NEW = 50000
TOTAL = PRIOR + NEW
ROOT_SEED = 2046120516
FIXTURE_ROOT = 2046120588
# The generic worker allocates 30,000 sequential slots by default.
# This isolated adapter uses a larger entropy block in all of its CLI modes.
worker.SEED_BLOCK = 60000


def stage_dir(directory=OUT):
    return worker.stage_dir(STAGE,directory)


def row_at(source,label):
    result, = [row for row in read(source) if row["anchor"]==label]
    return result


def archive_audit(run=None):
    """Replay the measured anchor and audit the separate historical planning cohort."""
    began = perf_counter()
    run = run or Run(SOURCE)
    preflight(run)
    raw = ROUND / "round_012" / "anchors" / LABEL
    batch.check_seal(raw / "FREEZE.sha256")
    assert abs(run.conf.target_coordinate(PARAMETER, VALUE) - COORDINATE) < 1e-12
    native = audit_observed(raw, run, PARAMETER, VALUE)
    observed = float(native["observed_statistic"])
    old = row_at(raw.parents[1] / "anchor_results.tsv", LABEL)
    assert abs(observed - float(old["observed_statistic"])) < 1e-12
    assert float(old["fixed_value"]) == VALUE
    slots = original_slots(raw, PARAMETER)
    records = archive_records(raw, PARAMETER, slots)
    assert len(slots) == len(records) == 199
    assert len({r["seed"] for r in slots}) == len({r["state_sha256"] for r in slots}) == 199
    historical = precision({int(r["replicate"]): r for r in records}, 199, observed, 0)
    assert (historical["pooled_verified"], historical["pooled_exceedances"],
            historical["pooled_unresolved"], historical["pooled_unrun"]) == (199, 13, 0, 0)
    planning_seed_ids = {row["seed"] for row in slots}
    planning_states = {row["state_sha256"] for row in slots}
    for folder, n, counts in ((SCREEN, 1599, (90, 7)), (OTHER_SCREEN, 799, (42, 2))):
        batch.check_seal(folder / "COLLECT.sha256")
        batch.check_seal(folder / "PLAN.sha256")
        screen, = read(folder / "anchor_results.tsv")
        assert screen["parameter"] == PARAMETER and float(screen["coordinate"]) == COORDINATE
        assert screen["quality_pass"] == "True" and screen["endpoint_eligible"] == "False"
        assert tuple(int(screen[k]) for k in ("fresh_exceedances", "fresh_unresolved")) == counts
        assert (int(screen["fresh_total"]), int(screen["inherited"])) == (n, 0)
        manifest = read(folder / "indexed_seed_manifest.tsv")
        assert len(manifest) == n
        for row in manifest:
            assert row["seed"] not in planning_seed_ids and row["state_sha256"] not in planning_states
            planning_seed_ids.add(row["seed"])
            planning_states.add(row["state_sha256"])
    result = dict(parameter=PARAMETER, coordinate=COORDINATE, value=VALUE, observed_statistic=observed,
                  observed_packet=str(raw.relative_to(ARCHIVES)), observed_seal_sha256=digest(raw / "FREEZE.sha256"),
                  observed_qualified_starts=native["starts"],
                  original_seed_manifest_sha256=digest(raw / "seed_manifest.tsv"),
                  planning_total=199, planning_verified=199, planning_exceedances=13, planning_unknown=0,
                  inherited_confirmatory_pairs=PRIOR, inherited_screen_pairs=0,
                  companion_094_collection_sha256=digest(SCREEN / "COLLECT.sha256"),
                  screen_094_collection_sha256=digest(OTHER_SCREEN / "COLLECT.sha256"), elapsed_seconds=perf_counter() - began,
                  timestamp_utc=utc(), status="Verified read-only")
    return raw, slots, records, result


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
    with TemporaryDirectory(prefix="v6-pwgd094-50000-fixture-") as tmp:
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
        for k, want in ((2610, "Inconclusive"), (2611, "Retained")):
            states = {i: dict(status="verified", statistic=float(i <= 13 or PRIOR < i <= PRIOR + k))
                      for i in range(1, TOTAL + 1)}
            test = precision(states, TOTAL, 1., PRIOR)
            assert test["fresh_decision"] == want and test["pooled_decision"] == "Retained"
        lines = path.read_bytes().splitlines(keepends=True)
        assert len(lines) == NEW + 1
        assert all(len(line) == plan["slot_width"] for line in lines[1:])
        assert (NEW - 1) // worker.SHARD == 195
        thresholds = {}
        for signed, limit, goal in (("fresh", 2611, "Retained"), ("pooled", 2607, "Retained")):
            for difference in (-1, 0):
                k = limit + difference if signed == "fresh" else limit + difference - 13
                sample = {i: dict(status="verified", statistic=float(i <= 13 or PRIOR < i <= PRIOR + k))
                          for i in range(1, TOTAL + 1)}
                assert precision(sample, TOTAL, 1., PRIOR)[signed + "_decision"] == (
                    goal if difference == 0 else "Inconclusive")
            thresholds[signed + "_retained_minimum"] = limit
        for signed, limit in (("fresh", 2390), ("pooled", 2414)):
            for difference in (0, 1):
                k = limit + difference if signed == "fresh" else limit + difference - 13
                sample = {i: dict(status="verified", statistic=float(i <= 13 or PRIOR < i <= PRIOR + k))
                          for i in range(1, TOTAL + 1)}
                assert precision(sample, TOTAL, 1., PRIOR)[signed + "_decision"] == (
                    "Excluded" if difference == 0 else "Inconclusive")
            thresholds[signed + "_excluded_maximum"] = limit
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

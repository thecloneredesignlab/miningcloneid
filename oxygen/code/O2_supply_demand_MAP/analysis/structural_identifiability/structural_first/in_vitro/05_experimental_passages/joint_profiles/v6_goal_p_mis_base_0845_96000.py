"""Bind one independently released V6 p_mis_base .845 confirmation array."""

import argparse
import csv
from pathlib import Path
from shutil import copyfile
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch
from time import perf_counter

import calibrate_bootstrap as batch
from scan import ARCHIVES, digest, read, write
import v6_postv7_runtime as worker
from v6_pair_array import locked
from v6_precision_followup import STATIC_FILES, utc
from v6_precision_pairs import precision


OUT = ARCHIVES / "20261206_v6_goal_p_mis_base_0845_96000_01"
PARAMETER = "p_mis_base"
VALUE = .0013354562152774621
COORDINATE = .845
STAGE = 1
PRIOR = 9600
NEW = 96000
TOTAL = PRIOR + NEW
ROOT_SEED = 2046120625
FIXTURE_ROOT = 2046120675
# Six digit records are required because the fixed pooled index reaches 105600.
# Set these only in this CLI, leaving previously released studies' physical readers unchanged.
SEED_BLOCK = 200000
ORIGINAL_SLOT_LINE = worker.slot_line


def slot_line(index, slot):
    return (f'{index:06d}\t{int(slot["replicate"]):06d}\t{slot["seed"]}\t{slot["state_sha256"]}\n').encode()


def stage_dir(directory=OUT):
    return worker.stage_dir(STAGE,directory)


def archive_audit(run=None):
    """Bind the complete old exact cohort and its authorized identical-draw overlay."""
    from v6_goal_p_mis_base_0845_9600 import OUT as earlier, archive_audit as native_audit
    from v6_goal_p_mis_base_0845_9600 import verify as verify_earlier

    began = perf_counter()
    raw, uninherited, old_records, native = native_audit(run)
    assert not uninherited and not old_records
    observed = native["observed_statistic"]
    assert observed == .6200172062744969 and int(native["observed_qualified_starts"]) == 3

    formal = earlier / "stages/stage_01"
    overlay = ARCHIVES / "20261206_v6_goal_p_mis_base_0845_9600_recovery_01"
    planning = ARCHIVES / "20261206_v6_goal_p_mis_base_0845_screen_recovery_01"
    for directory in (formal, overlay, planning):
        batch.check_seal(directory / "PLAN.sha256")
        batch.check_seal(directory / "COLLECT.sha256")
    assert digest(formal / "COLLECT.sha256") == "db5c465e667148e4d6443fe5a0edc43ef6b0c292e1e33465eabfcb87af7febee"
    assert digest(overlay / "COLLECT.sha256") == "8b38480b88c37772a24e79f3f44d30d1c95e48316ef7bfbcc12e766d6b497378"
    assert digest(planning / "COLLECT.sha256") == "4e093d6d68006a2ba498d0f9e51b42ac21f29a696057918cbb08f002d683c260"
    assert all(digest(raw / f) == digest(formal / "anchor" / f) for f in STATIC_FILES)
    prior, = read(formal / "anchor_results.tsv")
    assert prior["fresh_decision"] == prior["pooled_decision"] == "Inconclusive"
    assert prior["quality_pass"] == prior["endpoint_eligible"] == "True"
    assert tuple(int(prior[key]) for key in ("fresh_total","fresh_exceedances","fresh_unresolved","fresh_unrun")) == (9600,435,36,0)
    assert float(prior["observed_statistic"]) == observed
    corrected, = read(overlay / "overlay_result.tsv")
    assert tuple(int(corrected[key]) for key in ("fresh_total","fresh_exceedances","fresh_unresolved","fresh_unrun","recovered")) == (9600,437,1,0,35)
    pilot, = read(planning / "overlay_result.tsv")
    assert tuple(int(pilot[key]) for key in ("fresh_total","fresh_exceedances","fresh_unresolved","fresh_unrun")) == (1599,61,1,0)

    slots, records = [], {}
    batch.check_seal(formal / "anchor" / "FREEZE.sha256")
    with patch.object(worker, "SEED_BLOCK", 40000), patch.object(worker, "slot_line", ORIGINAL_SLOT_LINE):
        old_spec = verify_earlier(formal)
        disposition = read(formal / "pair_dispositions.tsv")
        assert len(disposition) == PRIOR
        for i, disp in enumerate(disposition, start=1):
            slot = worker.read_index(formal / "indexed_seed_manifest.tsv", old_spec, i)
            assert str(i) == disp["task_id"] == disp["replicate"] == slot["replicate"]
            assert slot["seed"] == disp["seed"]
            bucket, packet = worker.pair_location(formal, old_spec, i)
            seal = packet / "PAIR.sha256"
            assert digest(seal) == disp["receipt_sha256"]
            batch.check_seal(seal)
            fit = worker.completed(bucket, packet, old_spec, slot)
            assert fit["status"] == disp["result"]
            slots.append(slot)
            records[i] = fit
    assert len({row["seed"] for row in slots}) == len({row["state_sha256"] for row in slots}) == PRIOR
    assert len(records) == PRIOR
    unknown = {i for i, row in records.items() if row["status"] == "unresolved"}
    assert len(unknown) == 36
    tasks = read(overlay / "candidate_manifest.tsv")
    outcomes = read(overlay / "pair_overlay.tsv")
    assert len(tasks) == len(outcomes) == 36
    assert {int(row["replicate"]) for row in tasks} == {int(row["replicate"]) for row in outcomes} == unknown
    for task, outcome in zip(tasks, outcomes):
        i = int(task["replicate"])
        original = records[i]
        receipt = overlay / "pairs" / f'task_{int(task["overlay_task_id"]):05d}' / "RECOVERY.sha256"
        batch.check_seal(receipt)
        saved, = read(receipt.parent / "overlay_result.tsv")
        assert saved == outcome and saved["observations_generated"] == "False"
        assert saved["seed"] == task["seed"] == original["seed"] == slots[i - 1]["seed"]
        assert saved["arrays_sha256"] == task["arrays_sha256"] == original["observations_sha256"]
        assert task["input_seal_sha256"] == disposition[i - 1]["receipt_sha256"]
        assert task["state_sha256"] == slots[i - 1]["state_sha256"]
        if saved["status"] == "verified":
            assert 0 <= float(saved["statistic"])
            records[i] = dict(original, status="verified", statistic=saved["statistic"], reason="")
    totals = precision(records, PRIOR, observed, 0)
    assert tuple(totals["pooled_" + k] for k in (
        "total", "verified", "exceedances", "unresolved", "unrun")) == (9600,9599,437,1,0)
    native.update(prior_formal_collection_sha256=digest(formal / "COLLECT.sha256"),
                  prior_diagnostic_collection_sha256=digest(overlay / "COLLECT.sha256"),
                  planning_collection_sha256=digest(planning / "COLLECT.sha256"),
                  prior_total=9600, prior_exceedances=437, prior_unresolved=1,
                  verified_overlay=35, pilot_inherited=0, elapsed_seconds=perf_counter()-began,
                  timestamp_utc=utc())
    return raw, slots, [records[i] for i in range(1, PRIOR+1)], native


def proof(approval):
    approval=Path(approval)
    assert approval.name=="APPROVAL.sha256"
    batch.check_seal(approval)
    entries={n:h for h,n in batch.seal(approval)}
    assert "release.tsv" in entries and all(Path(name).name==name for name in entries)
    row,=read(approval.parent/"release.tsv")
    assert all(row[key]=="True" for key in worker.GATES)
    assert (int(row["stage"]),row["phase"],row["parameter"],row["side"])==(STAGE,"Confirmation",PARAMETER,"Lower")
    assert (float(row["coordinate"]),row["target"],int(row["new_pairs"]))==(COORDINATE,"Excluded",NEW)
    assert int(row["inherited"])==PRIOR and int(row["screening_pairs"])==0
    assert row["science_evidence_sha256"] in {h for n,h in entries.items() if n!="release.tsv"}
    assert row["science_evidence_sha256"] == "be16d2a4ffd743af732d5e804200036e7e932f5b18dc7de2594f605210c7e781"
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
    assert (spec["parameter"],spec["phase"],spec["side"],spec["target"])==(PARAMETER,"Confirmation","Lower","Excluded")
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
    with TemporaryDirectory(prefix="v6-pmis0845-96000-fixture-") as tmp:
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
        for cohort, limit in (("fresh",4953),("pooled",5420)):
            for difference in (-1,0):
                k = limit + difference if cohort=="fresh" else limit+difference-437
                sample = {i:dict(status="verified",statistic=float(i<=437 or PRIOR<i<=PRIOR+k)) for i in range(1,TOTAL+1)}
                sample[PRIOR] = dict(status="unresolved")
                assert precision(sample,TOTAL,1.,PRIOR)[cohort+"_decision"] == ("Retained" if difference==0 else "Inconclusive")
            thresholds[cohort+"_retained_minimum"]=limit
        for cohort, limit in (("fresh",4648),("pooled",5141)):
            for difference in (0,1):
                k = limit+difference if cohort=="fresh" else limit+difference-438
                sample = {i:dict(status="verified",statistic=float(i<=437 or PRIOR<i<=PRIOR+k)) for i in range(1,TOTAL+1)}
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

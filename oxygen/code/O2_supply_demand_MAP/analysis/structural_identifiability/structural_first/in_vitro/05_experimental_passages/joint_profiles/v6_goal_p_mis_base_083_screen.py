"""Bind one independently released V6 p_mis_base .83 independent screening array."""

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


OUT = ARCHIVES / "20261206_v6_goal_p_mis_base_083_screen_01"
ROUND = ARCHIVES / "20261204_v6_endpoint_confirmation_01" / "rounds"
LABEL = "p_mis_base_lower_09"
PARAMETER = "p_mis_base"
VALUE = 0.0011752901695224196
COORDINATE = .83
STAGE = 1
PRIOR = 0
NEW = 1599
TOTAL = PRIOR + NEW
ROOT_SEED = 2046120525
FIXTURE_ROOT = 2046120579


def stage_dir(directory=OUT):
    return worker.stage_dir(STAGE,directory)


def row_at(source,label):
    result, = [row for row in read(source) if row["anchor"]==label]
    return result


def archive_audit(run=None):
    """Validate the exact frozen generator, original history and separate planning overlay."""
    began = perf_counter()
    run = run or Run(SOURCE)
    preflight(run)
    raw = ROUND / "round_019/anchors" / LABEL
    batch.check_seal(raw / "FREEZE.sha256")
    assert abs(run.conf.target_coordinate(PARAMETER, VALUE) - COORDINATE) < 1e-12
    native = audit_observed(raw, run, PARAMETER, VALUE)
    observed = float(native["observed_statistic"])
    old = row_at(raw.parents[1] / "anchor_results.tsv", LABEL)
    assert observed == float(old["observed_statistic"]) == .6443955197050855
    assert float(old["fixed_value"]) == VALUE
    slots = original_slots(raw, PARAMETER)
    records = archive_records(raw, PARAMETER, slots)
    original = precision({int(r["replicate"]): r for r in records}, 199, observed, 0)
    assert tuple(original["pooled_"+k] for k in ("total","verified","exceedances","unresolved","unrun")) == (199,197,12,2,0)
    rotation = ARCHIVES / "20261205_v6_anchor_rotation_01"
    stage = rotation / "stages/stage_11"
    anchor = rotation / "anchors/a11_p_mis_base_lower"
    for seal in (stage / "PLAN.sha256", stage / "COLLECT.sha256", anchor / "FREEZE.sha256"):
        batch.check_seal(seal)
    assert all(digest(anchor/f) == digest(raw/f) for f in STATIC_FILES)
    report, = read(stage / "anchor_results.tsv")
    assert float(report["observed_statistic"]) == observed and float(report["value"]) == VALUE
    assert (int(report["fresh_total"]), int(report["fresh_exceedances"]), int(report["fresh_unresolved"])) == (600,31,1)
    assert report["packet"] == str(raw.relative_to(ARCHIVES))
    combined = read(anchor / "seed_manifest.tsv")
    assert len(combined) == 799 and combined[:199] == slots
    assert len({r["seed"] for r in combined}) == len({r["state_sha256"] for r in combined}) == 799
    dispositions = read(stage / "pair_dispositions.tsv")
    assert len(dispositions) == 600
    earlier = {}
    for slot, disposition in zip(combined[199:], dispositions):
        i = int(slot["replicate"])
        assert (disposition["replicate"], disposition["seed"]) == (slot["replicate"], slot["seed"])
        assert batch.state_hash(batch.entropy(slot)) == slot["state_sha256"]
        pair, = read(pair_dir(anchor, PARAMETER, i) / "pair.tsv")
        batch.pair_receipt(anchor, pair)
        assert pair["seed"] == slot["seed"] and float(pair["fixed_value"]) == VALUE
        earlier[i] = pair
    assert set(earlier) == set(range(200,800))
    assert {i for i,r in earlier.items() if r["status"] != "verified"} == {542}
    assert sum(float(r["statistic"]) >= observed for r in earlier.values() if r["status"] == "verified") == 31
    reference = ARCHIVES / "20261206_v6_goal_p_mis_base_083_recovery_01/recovery/stage_01"
    seal = reference / "COLLECT.sha256"
    batch.check_seal(seal)
    assert digest(seal) == "ebdf7b764eb937ce7b6951de3bb868c1bf4aec1c54efebca1e9be6c4b3fc925d"
    receipt = reference / "pairs/task_01/RECOVERY.sha256"
    batch.check_seal(receipt)
    corrected, = read(reference / "recovery_results.tsv")
    saved, = read(receipt.parent / "recovery_result.tsv")
    assert corrected == saved
    assert (corrected["replicate"], corrected["seed"], corrected["arm"], corrected["status"]) == (
        "542", "204612050400220542", "unrestricted", "verified")
    assert corrected["inactive_arm_preserved"] == "True" and corrected["generated_data"] == "False"
    assert corrected["exceedance"] == "True" and float(corrected["statistic"]) == .6562801159948322 > observed
    old542 = earlier[542]
    assert corrected["arrays_sha256"] == old542["observations_sha256"]
    result = dict(parameter=PARAMETER, coordinate=COORDINATE, value=VALUE, observed_statistic=observed,
                  observed_packet=str(raw.relative_to(ARCHIVES)), observed_seal_sha256=digest(raw / "FREEZE.sha256"),
                  observed_qualified_starts=native["starts"],
                  original_seed_manifest_sha256=digest(raw / "seed_manifest.tsv"),
                  original_total=199, original_exceedances=12, original_unknown=2,
                  planning_total=600, planning_exceedances=32, planning_unknown=0,
                  prior_plan_sha256=digest(stage / "PLAN.sha256"), prior_collection_sha256=digest(stage / "COLLECT.sha256"),
                  recovery_collection_sha256=digest(seal), historical_in_screen=0,
                  elapsed_seconds=perf_counter()-began, timestamp_utc=utc(), status="Verified read-only")
    return raw, combined, records, result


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
    assert row["science_evidence_sha256"] == "afb11ae954791ff81ceee56a73ccc7fd83c6408a41dbdcfe4ad13f1bab7fd4df"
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
    with TemporaryDirectory(prefix="v6-pmis083-screen-fixture-") as tmp:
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

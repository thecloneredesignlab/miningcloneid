"""Bind one independently released V6 buffer_smax .89 confirmation array."""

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
from v6_remaining_runtime import extended_prior
from v6_seven_fresh import preflight
from v6_sides import SOURCE


OUT = ARCHIVES / "20261206_v6_goal_buffer_smax_089_6400_01"
REPAIRS = ARCHIVES / "20261205_v6_endpoint_routes_01"
CLOSURE = ARCHIVES / "20261204_v6_precision_followup_01"
ROUND = ARCHIVES / "20261204_v6_endpoint_confirmation_01" / "rounds"
LABEL = "a14_buffer_smax_upper"
PARAMETER = "buffer_smax"
VALUE = .89
COORDINATE = .89
STAGE = 1
PRIOR = 1599
NEW = 6400
TOTAL = PRIOR + NEW
ROOT_SEED = 2046120521
FIXTURE_ROOT = 2046120583


def stage_dir(directory=OUT):
    return worker.stage_dir(STAGE,directory)


def row_at(source,label):
    result, = [row for row in read(source) if row["anchor"]==label]
    return result


def archive_audit(run=None):
    """Replay the measured anchor and reconcile its registered same-draw repairs."""
    began = perf_counter()
    run = run or Run(SOURCE)
    preflight(run)
    anchor = CLOSURE / "anchors" / LABEL
    old = row_at(CLOSURE / "precision_audit.tsv", LABEL)
    assert float(old["value"]) == VALUE and float(old["coordinate"]) == COORDINATE
    assert abs(run.conf.target_coordinate(PARAMETER, VALUE) - COORDINATE) < 1e-12
    raw, slots, records = extended_prior(anchor, old, CLOSURE, LABEL, PARAMETER)
    assert raw == ROUND / "round_011" / "anchors" / "buffer_smax_upper_11"
    assert len(slots) == len(records) == PRIOR
    assert len({r["seed"] for r in slots}) == len({r["state_sha256"] for r in slots}) == PRIOR
    native = audit_observed(raw, run, PARAMETER, VALUE)
    observed = float(native["observed_statistic"])
    assert observed == float(old["observed_statistic"]) == 2.504300465423512
    batch.check_seal(REPAIRS / "FINAL.sha256")
    recovered = REPAIRS / "recovery" / "stage_04"
    batch.check_seal(recovered / "COLLECT.sha256")
    repairs = [r for r in read(recovered / "recovery_results.tsv") if r["source_anchor"] == LABEL]
    expected = {127, 290, 295, 319, 339, 583, 596, 627, 677, 759, 797, 843, 912, 1020,
                1168, 1191, 1322, 1363, 1378, 1440, 1566}
    assert {int(r["replicate"]) for r in repairs} == expected and len(repairs) == len(expected)
    indexed = {int(r["replicate"]): r for r in records}
    assert {i for i, r in indexed.items() if r["status"] != "verified"} == expected
    for item in repairs:
        i = int(item["replicate"])
        prior = indexed[i]
        receipt = recovered / LABEL / "pairs" / PARAMETER / f"replicate_{i}"
        batch.check_seal(receipt / "ROUTE.sha256")
        assert item["seed"] == prior["seed"] == slots[i - 1]["seed"]
        assert item["observations_sha256"] == prior["observations_sha256"]
        assert digest(receipt / "observations.tsv") == item["file_sha256"]
        assert item["source_archive"] == CLOSURE.name and item["parameter"] == PARAMETER
        assert float(item["value"]) == VALUE and item["block"] == ("Inherited" if i <= 199 else "Fresh")
        assert item["old_status"] == "unresolved"
        case, = read(receipt / "route_pair.tsv")
        assert case["seed"] == item["seed"] and case["statistic"] == item["statistic"]
        assert case["status"] == item["new_status"]
        if i in {912, 1168}:
            assert item["new_status"] == "unresolved"
            continue
        assert item["new_status"] == "verified"
        statistic = float(item["statistic"])
        assert 0 <= statistic and (statistic >= observed) == (i == 1378)
        indexed[i] = dict(prior, status="verified", statistic=item["statistic"], reason="")
    pooled = precision(indexed, PRIOR, observed, 199)
    assert (pooled["pooled_verified"], pooled["pooled_exceedances"], pooled["pooled_unresolved"],
            pooled["pooled_unrun"]) == (1597, 59, 2, 0)
    assert (pooled["fresh_verified"], pooled["fresh_exceedances"], pooled["fresh_unresolved"],
            pooled["fresh_unrun"]) == (1398, 54, 2, 0)
    result = dict(parameter=PARAMETER, coordinate=COORDINATE, value=VALUE, observed_statistic=observed,
                  observed_packet=str(raw.relative_to(ARCHIVES)), observed_seal_sha256=digest(raw / "FREEZE.sha256"),
                  observed_qualified_starts=native["starts"],
                  calibration_archive_sha256=digest(CLOSURE / "FINAL.sha256"),
                  calibration_anchor_sha256=digest(anchor / "FREEZE.sha256"),
                  original_seed_manifest_sha256=digest(anchor / "seed_manifest.tsv"),
                  repair_archive_sha256=digest(REPAIRS / "FINAL.sha256"),
                  repair_collection_sha256=digest(recovered / "COLLECT.sha256"),
                  repaired_slots=len(repairs), pooled_prior_total=PRIOR, pooled_prior_verified=1597,
                  pooled_prior_exceedances=59, pooled_prior_unknown=2, pooled_prior_unrun=0,
                  historical_fresh_total=1400, historical_fresh_exceedances=54, historical_fresh_unknown=2,
                  elapsed_seconds=perf_counter() - began, timestamp_utc=utc(), status="Verified read-only")
    return raw, slots, [indexed[i] for i in range(1, PRIOR + 1)], result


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
    assert row["science_evidence_sha256"] == "36ec7749a61fa57a0b12d95f833270b793d4f21c3e83a34aece87d1b6f850f19"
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
                "prior_pairs.tsv":records,"prior_seed_manifest.tsv":slots}
        for file,items in tables.items():
            write(folder/file,items)
        batch.write_seal(ready,[folder/n for n in (*tables,"indexed_seed_manifest.tsv","anchor/FREEZE.sha256",
                                                   "approval/APPROVAL.sha256")])
        return observed


def verify(folder):
    spec=worker.verify_controls(folder)
    assert spec["adapter_sha256"]==digest(Path(__file__))
    assert (spec["parameter"],spec["phase"],spec["side"],spec["target"])==(PARAMETER,"Confirmation","Upper","Excluded")
    assert (float(spec["coordinate"]),float(spec["value"]))==(COORDINATE,VALUE)
    assert tuple(int(spec[k]) for k in ("stage","inherited","fresh","total","root_seed","pilot_draws_inherited"))==(
        STAGE,PRIOR,NEW,TOTAL,ROOT_SEED,0)
    return spec


def array_options(directory=OUT):
    verify(stage_dir(directory))
    return worker.array_options(STAGE,directory)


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
    with TemporaryDirectory(prefix="v6-buffer089-fixture-") as tmp:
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

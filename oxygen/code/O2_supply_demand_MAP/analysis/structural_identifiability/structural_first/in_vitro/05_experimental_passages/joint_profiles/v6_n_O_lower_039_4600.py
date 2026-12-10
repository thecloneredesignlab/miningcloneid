"""Bind one independently released V6 n_O .39 confirmation array."""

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


OUT = ARCHIVES / "20261205_v6_n_O_lower_039_4600_01"
REGISTER = ARCHIVES / "20261205_v6_anchor_rotation_01"
CLOSURE = ARCHIVES / "20261204_v6_closure_confirmation_01"
ROUND = ARCHIVES / "20261204_v6_endpoint_confirmation_01" / "rounds"
LABEL = "a13_n_O_lower"
PARAMETER = "n_O"
VALUE = 1.950061
COORDINATE = .39
STAGE = 1
PRIOR = 1599
NEW = 4600
TOTAL = PRIOR + NEW
ROOT_SEED = 2046120507
FIXTURE_ROOT = 2046120597


def stage_dir(directory=OUT):
    return worker.stage_dir(STAGE,directory)


def row_at(source,label):
    result, = [row for row in read(source) if row["anchor"]==label]
    return result


def archive_audit(run=None):
    """Check both native observed fits, all original receipts, and cohort separation."""
    began=perf_counter()
    run=run or Run(SOURCE)
    preflight(run)
    batch.check_seal(REGISTER/"FINAL.sha256")
    registry=read(REGISTER/"tested_values.tsv")
    inner,= [row for row in registry if row["parameter"]==PARAMETER and
              abs(float(row["coordinate"])-COORDINATE)<1e-12]
    outer,= [row for row in registry if row["parameter"]==PARAMETER and
              abs(float(row["coordinate"])-.43)<1e-12]
    anchor=CLOSURE/"anchors"/LABEL
    assert ARCHIVES/inner["packet"]==anchor
    old=row_at(CLOSURE/"precision_audit.tsv",LABEL)
    assert float(old["value"])==VALUE and float(old["coordinate"])==COORDINATE
    raw, slots, records = extended_prior(anchor,old,CLOSURE,LABEL,PARAMETER)
    assert raw==ROUND/"round_012"/"anchors"/"n_O_lower_16"
    assert len(slots)==len(records)==PRIOR
    assert len({r["seed"] for r in slots})==len({r["state_sha256"] for r in slots})==PRIOR
    inner_obs=audit_observed(raw,run,PARAMETER,VALUE)
    observed=float(inner_obs["observed_statistic"])
    pooled=precision({int(r["replicate"]):r for r in records},PRIOR,observed,199)
    assert (pooled["pooled_exceedances"],pooled["pooled_unresolved"],pooled["pooled_unrun"])==(57,3,0)
    assert (pooled["fresh_exceedances"],pooled["fresh_unresolved"],pooled["fresh_unrun"])==(53,2,0)
    retained=ARCHIVES/outer["packet"]
    assert retained==ROUND/"round_009"/"anchors"/"n_O_lower" and outer["decision"]=="Retained"
    biological=float(outer["value"])
    assert abs(run.conf.target_coordinate(PARAMETER,biological)-.43)<1e-12
    outer_obs=audit_observed(retained,run,PARAMETER,biological)
    outer_slots=original_slots(retained,PARAMETER)
    outer_pairs=archive_records(retained,PARAMETER,outer_slots)
    outer_stats=precision({int(r["replicate"]):r for r in outer_pairs},199,float(outer_obs["observed_statistic"]),0)
    assert (outer_stats["pooled_verified"],outer_stats["pooled_exceedances"],outer_stats["pooled_unresolved"])==(194,20,5)
    assert outer_stats["pooled_decision"]=="Retained"
    terminal=row_at(retained.parents[1]/"anchor_results.tsv",retained.name)
    assert terminal["decision"]=="Retained" and abs(float(terminal["monte_carlo_95_lower"])-
           outer_stats["pooled_cp_lower"])<1e-12
    for field in ("seed","state_sha256"):
        assert not {r[field] for r in slots}&{r[field] for r in outer_slots}
    assert digest(raw/"baseline_vector.tsv")==digest(retained/"baseline_vector.tsv")
    result=dict(parameter=PARAMETER,coordinate=COORDINATE,value=VALUE,observed_statistic=observed,
                observed_packet=str(raw.relative_to(ARCHIVES)),observed_seal_sha256=digest(raw/"FREEZE.sha256"),
                observed_generator_sha256=digest(raw/"generator_vectors.tsv"),
                observed_qualified_starts=inner_obs["starts"],
                observed_minimum_donor_margin=inner_obs["minimum_supply_margin"],
                calibration_archive_sha256=digest(CLOSURE/"FINAL.sha256"),
                calibration_anchor_sha256=digest(anchor/"FREEZE.sha256"),
                original_seed_manifest_sha256=digest(anchor/"seed_manifest.tsv"),
                pooled_prior_total=PRIOR,pooled_prior_verified=pooled["pooled_verified"],
                pooled_prior_exceedances=57,pooled_prior_unknown=3,pooled_prior_unrun=0,
                historical_fresh_total=1400,historical_fresh_exceedances=53,historical_fresh_unknown=2,
                retained_coordinate=.43,retained_value=biological,retained_total=199,retained_verified=194,
                retained_exceedances=20,retained_unknown=5,retained_cp95_lower=outer_stats["pooled_cp_lower"],
                retained_packet=str(retained.relative_to(ARCHIVES)),
                retained_seal_sha256=digest(retained/"FREEZE.sha256"),
                retained_seed_manifest_sha256=digest(retained/"seed_manifest.tsv"),
                original_cohorts_disjoint=True,offset_if_excluded=.04,
                elapsed_seconds=perf_counter()-began,timestamp_utc=utc(),status="Verified read-only")
    return raw,slots,records,result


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
                      total=TOTAL,root_seed=ROOT_SEED,observed_statistic=audit["observed_statistic"],
                      retained_coordinate=.43,conditional_bracket_width=.04,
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
    assert (spec["parameter"],spec["phase"],spec["side"],spec["target"])==(PARAMETER,"Confirmation","Lower","Excluded")
    assert (float(spec["coordinate"]),float(spec["value"]),float(spec["retained_coordinate"]))==(COORDINATE,VALUE,.43)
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
    with TemporaryDirectory(prefix="v6-no039-fixture-") as tmp:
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

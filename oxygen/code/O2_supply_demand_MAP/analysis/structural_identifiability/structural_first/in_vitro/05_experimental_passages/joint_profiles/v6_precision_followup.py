"""Extend the registered V6 three-readout endpoint calibration on RED."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from html import escape
import math
import os
from pathlib import Path
import resource
import shlex
from shutil import copyfile
import sys

import numpy as np

import calibrate_bootstrap as batch
from bootstrap_pilot import verify_likelihood_scale
from recover_bootstrap_pairs import review_arm
from scan import ARCHIVES, ROOT, Run, apply_fixed, cpu, digest, exact_margins, read, write
from v6_anchor import prepare
from v6_confirm_endpoints import ORIGINAL, OUT as PREVIOUS, point_key, scheduler
from v6_pair_array import audit_archived, locked, pair_dir
from v6_panel import Links, plot
from v6_precision_pairs import execute, precision, recover
from v6_sides import FIRST, SECOND, SOURCE, inventory

OUT = ARCHIVES / "20261204_v6_precision_followup_01"
ROOT_SEED = 2046120401
FIRST_COHORT = (
    ("buffer_n_exp", "Lower", 2.630267991895381),
    ("buffer_n_exp", "Upper", 4.08423865267452),
    ("buffer_n_exp", "Upper", 4.168693834703355),
    ("gamma_growth", "Lower", 1.5),
    ("gamma_growth", "Upper", 2.062812445275098),
    ("n_O", "Upper", 3.950021),
    ("n_O", "Upper", 4.050019),
)
SECOND_COHORT = (
    ("p_mis_base", "Lower", .0002329918891643554),
    ("p_mis_base", "Lower", .0023230721800262285),
    ("k_o_mis", "Upper", 3.928125903158923e-5),
    ("k_o_mis", "Upper", 5.744297167488408e-5),
    ("k_o_mis", "Upper", 9.063557592801275e-5),
    ("p_wgd", "Upper", .001),
    ("buffer_smax", "Upper", .89),
    ("buffer_smax", "Upper", .92),
    ("mu_hp", "Upper", .0139157884185687),
    ("mu_hp", "Upper", .01573447854035442),
    ("gamma_mu", "Upper", 3.5),
    ("n_O", "Lower", 1.850063),
    ("n_O", "Lower", 2.100058),
)
RECOVERY = {"buffer_n_exp": (4.08423865267452, 5), "k_o_mis": (3.928125903158923e-5, 5),
            "buffer_smax": (.85, 6)}
DOMAINS = {"gamma_growth": "Lower", "p_wgd": "Upper", "gamma_mu": "Upper"}
STATIC_FILES = ("anchors.tsv", "baseline_vector.tsv", "generator_vectors.tsv", "observed_receipt.tsv")
CODE_FILES = ("v6_precision_followup.py", "v6_precision_pairs.py", "v6_pair_array.py",
              "v6_confirm_endpoints.py", "v6_sides.py", "v6_panel.py", "v6_anchor.py", "scan.py",
              "bootstrap_pilot.py", "calibrate_bootstrap.py", "recover_bootstrap_pairs.py")


def utc():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def lookup(points, name, value):
    point, = (r for r in points if r["parameter"] == name and
              math.isclose(float(r["value"]), value, rel_tol=5e-13, abs_tol=1e-14))
    return point


def original_slots(anchor, name):
    frozen = read(anchor / "seed_manifest.tsv")
    assert [int(r["replicate"]) for r in frozen] == list(range(1, 200))
    assert all(r["parameter"] == name for r in frozen)
    assert len({r["seed"] for r in frozen}) == len({r["state_sha256"] for r in frozen}) == 199
    return frozen


def archive_records(anchor, name, frozen):
    prior = {int(r["replicate"]): r for r in read(anchor / "prior_pairs.tsv")}
    if prior:
        design, = (r for r in read(anchor.parents[1] / "anchors.tsv") if r["anchor"] == anchor.name)
        source = ARCHIVES / design["inherited_from"]
        batch.check_seal(source / "FREEZE.sha256")
        assert all(digest(source / f) == digest(anchor / f) for f in (*STATIC_FILES, "seed_manifest.tsv"))
    records = []
    for row in frozen:
        index = int(row["replicate"])
        place = pair_dir(anchor, name, index)
        execution = read(place / "execution.tsv")
        candidate = read(place / "pair.tsv")
        if execution or (candidate and not prior):
            record, = candidate
            batch.pair_receipt(anchor, record)
            if execution:
                event, = execution
                assert event["status"] == record["status"] and event["seed"] == record["seed"]
        elif index in prior:
            record = prior[index]
            batch.pair_receipt(source, record)
        else:
            continue
        assert record["seed"] == row["seed"] and int(record["replicate"]) == index
        assert batch.state_hash(batch.entropy(row)) == row["state_sha256"]
        records.append(record)
    assert len(records) == 199
    return records


def audit_observed(anchor, run, name, value, domain=""):
    batch.check_seal(anchor / "FREEZE.sha256")
    observed, = read(anchor / "anchors.tsv")
    receipt, = read(anchor / "observed_receipt.tsv")
    assert name == observed["parameter"] == receipt["parameter"]
    assert value == float(observed["fixed_value"]) == float(receipt["fixed_value"])
    fixed = run.conf.constraints(name, value)
    base = run.baseline_x()
    baseline, = read(anchor / "baseline_vector.tsv")
    assert np.array_equal(run.conf.vector(baseline), base)
    generator, = read(anchor / "generator_vectors.tsv")
    x = run.conf.vector(generator)
    assert np.array_equal(apply_fixed(x, fixed), x)
    minimum_margin = float(min(exact_margins(run.model, run.conf.unmap(x)[0])))
    assert minimum_margin >= 0
    floor, qualified = review_arm(run, read(anchor / "observed" / "attempts.tsv"), fixed)
    assert len(qualified) == int(receipt["qualifying_starts"]) >= 2
    selected = qualified[0]
    assert selected["attempt"] == observed["attempt"] and np.array_equal(run.conf.vector(selected), x)
    assert float(selected["loss"]) - float(floor["loss"]) <= .02 + 1e-12
    for r in qualified[:2]:
        check, _ = run.accept(run.conf.vector(r), run.start(r), fixed, name, value, r["attempt"],
                              "Sealed restricted endpoint", "Replay", {}, saved=r)
        assert check["outcome"] == "qualified"
    independent, signed = verify_likelihood_scale(run.model, base, x, run.conf)
    assert abs(signed - float(observed["observed_signed_rise"])) < 2e-7
    assert abs(independent - float(observed["independent_likelihood_rise"])) < 2e-7
    assert abs(max(0., signed) - float(observed["observed_statistic"])) < 2e-7
    if domain:
        registered, = (r for r in read(FIRST / "endpoint_register.tsv") if r["parameter"] == name)
        assert float(registered["domain_" + domain.lower()]) == value
        assert abs(run.conf.target_coordinate(name, value) - (0 if domain == "Lower" else 1)) < 1e-10
    return dict(parameter=name, value=value, domain_side=domain, starts=len(qualified),
                minimum_supply_margin=minimum_margin, observed_statistic=observed["observed_statistic"],
                replayed_statistic=max(0., signed), observed_loss=observed["observed_restricted_J"],
                observed_seal_sha256=digest(anchor / "FREEZE.sha256"), status="Verified")


def prior_preflight():
    batch.check_seal(ORIGINAL / "FINAL.sha256")
    batch.check_seal(PREVIOUS / "FINAL.sha256")
    batch.check_seal(SOURCE / "SHA256SUMS")
    run = Run(SOURCE)
    real, = read(SOURCE / "baseline.tsv")
    baseline = run.model.score(run.conf.unmap(run.baseline_x())[0])["loss"]
    assert abs(baseline - float(real["selected_loss"])) < 1e-7
    assert (run.model.contract, run.model.n, len(run.model.dead), run.model.kary.shape,
            int(run.model.kary.sum())) == ("J", 225, 195, (6, 133), 104)
    assert np.array_equal(run.model.indices[run.model.death_log_index], run.model.classifier_slots)
    points = read(PREVIOUS / "tested_values.tsv")
    prior = read(PREVIOUS / "endpoint_status.tsv")
    assert [r["status"] for r in inventory(run, points)] == [r["status"] for r in prior]
    assert len(prior) == 28 and sum(r["status"] == "Unresolved" for r in prior) == 12

    audit = []
    for name, side, probe in (*FIRST_COHORT, *SECOND_COHORT):
        if DOMAINS.get(name) == side:
            point = lookup(points, name, probe)
            audit.append(audit_observed(ARCHIVES / point["packet"], run, name, float(point["value"]), side))
    assert len(audit) == 3
    write(OUT / "domain_audit.tsv", audit)

    recovery_tasks = []
    replay = []
    for name, (value, expected) in RECOVERY.items():
        point = lookup(points, name, value)
        archive = ARCHIVES / point["packet"]
        frozen = original_slots(archive, name)
        results = archive_records(archive, name, frozen)
        failures = [int(r["replicate"]) for r in results if r["status"] == "unresolved"]
        assert len(failures) == expected
        control = int(next(r["replicate"] for r in results if r["status"] == "verified"))
        replay.append(audit_archived(archive, name, control))
        for index in failures:
            replay.append(audit_archived(archive, name, index))
            dest = pair_dir(OUT / "recovery" / name, name, index)
            recovery_tasks.append((archive, pair_dir(archive, name, index), dest, index, frozen[index - 1]))
    assert len(recovery_tasks) == 16 and len(replay) == 19
    write(OUT / "archived_pair_replay.tsv", replay)
    with ProcessPoolExecutor(max_workers=min(int(os.environ["SLURM_CPUS_PER_TASK"]), 8)) as pool:
        results = [pool.submit(recover, *args) for args in recovery_tasks]
        reviewed = [task.result() for task in results]
    write(OUT / "pair_recovery.tsv", reviewed)
    write(OUT / "preflight.tsv", [dict(status="Verified", baseline_j=baseline, pair_replays=len(replay),
          reviewed_pairs=len(reviewed), recovered_pairs=sum(r["new_status"] == "verified" for r in reviewed),
          domain_faces=len(audit), counts=225, death=195, karyotype_histograms=6, scored_cells=104,
          threads_per_pair=1, initial_release_gate="None", cpu_time_gate="None",
          python=sys.version.split()[0], native_sha256=digest(Path(os.environ["V6_NATIVE_LIB"])))])
    print(f"Preflight passed. Replayed 16 frozen failures and three domain faces. "
          f"Recovered {sum(r['new_status'] == 'verified' for r in reviewed)} of 16.", flush=True)
    return run, points


def fresh_seeds(name, code, start, stop):
    for j in range(start, stop + 1):
        yield dict(parameter=name, root_seed=ROOT_SEED, batch_size=1599, anchor_code=code,
                   replicate=j, seed=ROOT_SEED * 1_000_000 + code * 10_000 + j,
                   rng="PCG64 via NumPy SeedSequence", state_sha256=batch.state_hash([ROOT_SEED, 1599, code, j]))


def freeze_anchor(spec, source, frozen, prior):
    anchor = OUT / "anchors" / spec["anchor"]
    anchor.mkdir(parents=True)
    for f in STATIC_FILES:
        copyfile(source / f, anchor / f)
    start = len(frozen) + 1
    rows = [*frozen, *fresh_seeds(spec["parameter"], spec["code"], start, 1599)]
    write(anchor / "seed_manifest.tsv", rows)
    write(anchor / "prior_pairs.tsv", prior)
    write(anchor / "prior_failure_count.tsv", [dict(failed=sum(r["status"] != "verified" for r in prior))])
    batch.write_seal(anchor / "FREEZE.sha256", [p for p in anchor.iterdir() if p.is_file()])
    return dict(spec, input_sha256=digest(anchor / "FREEZE.sha256"), source_sha256=digest(source / "FREEZE.sha256"),
                inherited_verified=sum(r["status"] == "verified" for r in prior), inherited_slots=len(frozen))


def historical_seed_index():
    paths = [*ORIGINAL.glob("batch_*/all_seeds.tsv"), *SECOND.glob("anchor_*/seed_manifest.tsv"),
             *PREVIOUS.glob("rounds/*/anchors/*/seed_manifest.tsv"),
             ARCHIVES / "20261124_joint_support_first_release_01" / "seed_manifest.tsv",
             ARCHIVES / "20261123_bootstrap_J_4anchors_B199_01" / "seed_manifest.tsv",
             SOURCE / "bootstrap_pilot_pairs.tsv"]
    return {key: {r[key] for p in paths for r in read(p) if r.get(key)} for key in ("seed", "state_sha256")}


def freeze_registered(run, points):
    specs, audits = [], []
    recovery = {(r["parameter"], int(r["replicate"])): r for r in read(OUT / "pair_recovery.tsv")
                if r["new_status"] == "verified"}
    cohort = (*FIRST_COHORT, *SECOND_COHORT)
    for code, (name, side, value) in enumerate(cohort, 1):
        point = lookup(points, name, value)
        source = ARCHIVES / point["packet"]
        frozen = original_slots(source, name)
        audits.append(audit_observed(source, run, name, float(point["value"])))
        prior = archive_records(source, name, frozen)
        if name in RECOVERY and value == RECOVERY[name][0]:
            for idx, row in enumerate(prior):
                key = (name, int(row["replicate"]))
                if key in recovery:
                    p = pair_dir(OUT / "recovery" / name, name, key[1])
                    updated, = read(p / "recovery_pair.tsv")
                    assert updated["observations_sha256"] == row["observations_sha256"]
                    assert updated["seed"] == row["seed"] and row["status"] == "unresolved"
                    prior[idx] = updated
        spec = dict(anchor=f"a{code:02d}_{name}_{side.lower()}", code=code, parameter=name, side=side,
                    value=point["value"], coordinate=point["coordinate"], packet=point["packet"],
                    source_point=1, cohort=1 if code <= len(FIRST_COHORT) else 2)
        specs.append(freeze_anchor(spec, source, frozen, prior))
    assert len(specs) == 20
    occupied = historical_seed_index()
    new_count = 0
    for spec in specs:
        for r in read(OUT / "anchors" / spec["anchor"] / "seed_manifest.tsv")[199:]:
            for key, pool in occupied.items():
                assert r[key] not in pool
                pool.add(r[key])
            new_count += 1
    assert new_count == 20 * 1400
    write(OUT / "generator_audit.tsv", audits)
    write(OUT / "anchors.tsv", specs)
    write(OUT / "seed_audit.tsv", [dict(anchors=20, possible_new_draws=new_count,
                                        initial_reused_slots=sum(r["inherited_slots"] for r in specs),
                                        global_seed_and_state_uniqueness=True)])
    return specs


def submit(mode, number, after="", slots=0):
    tag = f"v6-precision-1204-{mode}-{number:02d}"
    assert not scheduler("squeue", "--name", tag, "-h", "-o", "%F")
    root = Path(os.environ["V6_ROOT"])
    command = [sys.executable, "-Bu", str(Path(__file__).resolve()), mode, str(number)]
    shell = f"set -e; export V6_ROOT={shlex.quote(str(root))}; source {shlex.quote(str(root / 'ops/runtime.sh'))}; exec {shlex.join(command)}"
    options = ["--parsable", "--account=tao.li2", "--partition=red", "--qos=xxlarge", "--ntasks=1",
               "--cpus-per-task=1" if slots else "--cpus-per-task=8",
               "--mem=2G" if slots else "--mem=12G", "--time=12:00:00", "--chdir", str(ROOT),
               "--job-name", tag, "--open-mode=append", "--output",
               str(OUT / "logs" / (tag + ("-%A_%a.out" if slots else "-%j.out")))]
    if slots:
        options.append(f"--array=1-{slots}")
    if after:
        options.append(f"--dependency={after}")
    job = scheduler("sbatch", *options, f"--wrap={shell}").split(";")[0]
    assert job.isdigit()
    return job


def stage_dir(number):
    return OUT / "stages" / f"stage_{number:02d}"


def dispatch(specs, number, previous, total):
    stage = stage_dir(number)
    stage.mkdir(parents=True)
    tasks = []
    for spec in specs:
        anchor = OUT / "anchors" / spec["anchor"]
        batch.check_seal(anchor / "FREEZE.sha256")
        assert digest(anchor / "FREEZE.sha256") == spec["input_sha256"]
        initial = int(spec["inherited_slots"])
        lower = 799 if total == 1599 else initial
        for row in read(anchor / "seed_manifest.tsv")[lower:total]:
            tasks.append(dict(task_id=len(tasks) + 1, anchor=spec["anchor"], parameter=spec["parameter"],
                              total=total, replicate=row["replicate"], seed=row["seed"],
                              seal_sha256=spec["input_sha256"]))
    assert tasks and len({r["seed"] for r in tasks}) == len(tasks)
    write(stage / "task_manifest.tsv", tasks)
    write(stage / "anchors.tsv", specs)
    batch.write_seal(stage / "PLAN.sha256", [stage / "task_manifest.tsv", stage / "anchors.tsv"])
    job = submit("pair", number, f"afterok:{previous}", len(tasks))
    write(stage / "submission.tsv", [dict(array=job, controller="", total=total, tasks=len(tasks),
                                          cpus_per_task=1, qos="xxlarge", submitted_utc=utc())])
    collector = submit("control", number, f"afterany:{job}")
    receipt, = read(stage / "submission.tsv")
    receipt["controller"] = collector
    write(stage / "submission.tsv", [receipt])
    print(f"Stage {number}: submitted {len(tasks)} one-core pair tasks for {len(specs)} anchors, "
          f"RED array {job}; collector {collector}.", flush=True)


def slurm_cpu(value):
    if not value:
        return 0.
    days, sep, clock = value.partition("-")
    if not sep:
        days, clock = "0", days
    return 86400 * int(days) + sum(float(v) * 60 ** i for i, v in enumerate(reversed(clock.split(":"))))


def collect(number):
    stage = stage_dir(number)
    batch.check_seal(stage / "PLAN.sha256")
    job, = read(stage / "submission.tsv")
    output = scheduler("sacct", "-n", "-P", "-j", job["array"],
                       "--format=JobID%32,JobIDRaw%32,State,ExitCode,ElapsedRaw,TotalCPU,AllocCPUS")
    (stage / "slurm_accounting.tsv").write_text(
        "job_id\traw_job_id\tstate\texit_code\telapsed_seconds\ttotal_cpu\tallocated_cpus\n" +
        output.replace("|", "\t") + "\n")
    totals = int(job["total"])
    tasks, dispositions, results = read(stage / "task_manifest.tsv"), [], []
    for spec in read(stage / "anchors.tsv"):
        anchor = OUT / "anchors" / spec["anchor"]
        batch.check_seal(anchor / "FREEZE.sha256")
        observed, = read(anchor / "anchors.tsv")
        prior = {int(r["replicate"]): r for r in read(anchor / "prior_pairs.tsv")}
        ledger = {int(r["replicate"]): r for r in read(anchor / "admission.tsv")}
        frozen = read(anchor / "seed_manifest.tsv")[:totals]
        assert len(frozen) == totals
        for row in frozen[int(spec["inherited_slots"]):]:
            index = int(row["replicate"])
            place = pair_dir(anchor, row["parameter"], index)
            terminal = read(place / "pair.tsv")
            state = ledger.get(index, {}).get("state", "not_admitted")
            if terminal:
                record, = terminal
                batch.pair_receipt(anchor, record)
                assert record["seed"] == row["seed"] and float(record["fixed_value"]) == float(spec["value"])
                prior[index] = record
            elif state in ("admitted", "technical_failure"):
                prior[index] = dict(status="unresolved")
        for task in (r for r in tasks if r["anchor"] == spec["anchor"]):
            index = int(task["replicate"])
            state = ledger.get(index, {}).get("state", "not_admitted")
            place = pair_dir(anchor, spec["parameter"], index)
            completed = read(place / "execution.tsv")
            spent = completed[0]["new_cpu_seconds"] if completed else ""
            record = prior.get(index, {})
            dispositions.append(dict(task, admission=state, result=record.get("status", "unrun"),
                                     reason=record.get("reason", ""), new_cpu_seconds=spent))
        cutoff = int(spec["inherited_slots"])
        stats = precision(prior, totals, float(observed["observed_statistic"]), cutoff)
        results.append(dict(spec, stage=number, observed_statistic=observed["observed_statistic"], **stats))
    assert len(dispositions) == len(tasks) == int(job["tasks"])
    infrastructure = sum(r["admission"] in ("admitted", "technical_failure", "not_admitted")
                         and r["result"] != "verified" and not r["new_cpu_seconds"] for r in dispositions)
    write(stage / "pair_dispositions.tsv", sorted(dispositions, key=lambda r: int(r["task_id"])))
    write(stage / "anchor_results.tsv", results)
    members = {f"{job['array']}_{r['task_id']}" for r in tasks}
    accounted = [r for r in read(stage / "slurm_accounting.tsv") if r["job_id"] in members]
    count_accounted = len(accounted)
    assert count_accounted == len(tasks), "Missing per-task RED accounting"
    # Keep incomplete waves visible. Never treat missing tasks as tail negatives.
    write(stage / "accounting.tsv", [dict(stage=number, **job, red_tasks_accounted=count_accounted,
          verified=sum(r["result"] == "verified" for r in dispositions),
          unresolved=sum(r["result"] == "unresolved" for r in dispositions),
          unrun=sum(r["result"] == "unrun" for r in dispositions), infrastructure_unknown=infrastructure,
          pair_core_hours=sum(float(r["new_cpu_seconds"] or 0) for r in dispositions) / 3600,
          red_pair_core_hours=sum(slurm_cpu(r["total_cpu"]) for r in accounted) / 3600,
          red_task_nonzero_exits=sum(r["state"] != "COMPLETED" or r["exit_code"] != "0:0" for r in accounted),
          complete_ledger=True, widespread_infrastructure_failure=infrastructure > max(4, .01 * len(tasks)))])
    print(f"Stage {number} collected {len(tasks)} tasks. {infrastructure} infrastructure-unknown outcomes.", flush=True)


def recovered_points(original):
    from v6_precision_pairs import bounds, decision

    updates = []
    reviewed = read(OUT / "pair_recovery.tsv")
    for name, (value, _) in RECOVERY.items():
        point = lookup(original, name, value)
        anchor = ARCHIVES / point["packet"]
        old, = read(anchor / "calibration.tsv")
        observed, = read(anchor / "anchors.tsv")
        selected = [r for r in reviewed if r["parameter"] == name and r["new_status"] == "verified"]
        k = int(old["verified_exceedances"]) + sum(float(r["statistic"]) >= float(observed["observed_statistic"])
                                                    for r in selected)
        f = int(old["unresolved"]) + int(old["unrun"]) - len(selected)
        verdict = decision(bounds(199, k, f, .05))
        updates.append(dict(point, decision=verdict, source="RED archived pair recovery",
                            reason=f"{len(selected)} old paired outcomes recovered; k={k}, unknown={f}, B=199"))
    return updates


def state(run):
    original = read(PREVIOUS / "tested_values.tsv")
    points = {point_key(p): p for p in original}
    points.update({point_key(p): p for p in recovered_points(original)})
    results = {}
    for stage in sorted((OUT / "stages").glob("stage_*")):
        for r in read(stage / "anchor_results.tsv"):
            results[r["anchor"]] = r
            row = dict(parameter=r["parameter"], value=r["value"], coordinate=r["coordinate"],
                       decision=r["decision"], source="RED extended paired bootstrap",
                       packet=str((OUT / "anchors" / r["anchor"]).relative_to(ARCHIVES)),
                       reason=f'Pooled {r["pooled_decision"].lower()}, fresh {r["fresh_decision"].lower()}; '
                              f'{r["pooled_verified"]}/{r["pooled_total"]} verified')
            points[point_key(row)] = row
    all_points = list(points.values())
    return inventory(run, all_points), all_points, results


def useful_extension(run, sides, result):
    if result["decision"] != "Inconclusive":
        return False
    side, = (r for r in sides if (r["parameter"], r["side"]) == (result["parameter"], result["side"]))
    if side["status"] != "Unresolved":
        return False
    conf = run.conf
    lo, hi = sorted(conf.target_coordinate(result["parameter"], float(v))
                    for v in (side["supported"], side["excluded"] or side["domain_bound"]))
    return lo - 1e-10 <= float(result["coordinate"]) <= hi + 1e-10


def conditional_flank(run):
    name, side, value, code = "gamma_mu", "Upper", 3.454, 21
    loc = run.conf.target_coordinate(name, value)
    source = OUT / "conditional_flank"
    source.mkdir()
    spec = dict(batch=ROOT_SEED - 2030000000, slot=code, parameter=name, side=side, value=value,
                coordinate=loc, source="Registered conditional gamma_mu flank")
    neighbors = []
    for point in read(PREVIOUS / "tested_values.tsv"):
        vector = ARCHIVES / point["packet"] / "generator_vectors.tsv"
        if point["parameter"] == name and vector.is_file():
            neighbors.append(dict(coordinate=point["coordinate"], vector=str(vector.relative_to(ROOT))))
    write(source / "design.tsv", [spec])
    prepare(source, spec, list(fresh_seeds(name, code, 1, 1599)), neighbors)
    if not (source / "anchors.tsv").is_file():
        write(OUT / "conditional_flank.tsv", [dict(parameter=name, value=value,
              status="Observed constrained start agreement failed", registered_coordinate=loc)])
        return None
    audit_observed(source, run, name, value)
    spec = dict(anchor=f"a{code:02d}_{name}_{side.lower()}", code=code, parameter=name,
                side=side, value=value, coordinate=loc, packet=str(source.relative_to(ARCHIVES)),
                source_point=0, cohort=3)
    result = freeze_anchor(spec, source, [], [])
    occupied = historical_seed_index()
    for r in read(OUT / "anchors.tsv"):
        for row in read(OUT / "anchors" / r["anchor"] / "seed_manifest.tsv")[199:]:
            for key in occupied:
                occupied[key].add(row[key])
    for row in read(OUT / "anchors" / result["anchor"] / "seed_manifest.tsv"):
        for key in occupied:
            assert row[key] not in occupied[key]
            occupied[key].add(row[key])
    write(OUT / "conditional_flank.tsv", [dict(parameter=name, value=value,
          status="Frozen after exclusion at the domain face", registered_coordinate=loc)])
    write(OUT / "anchors.tsv", [*read(OUT / "anchors.tsv"), result])
    return result


def should_run_flank(run, sides, results):
    side, = (r for r in sides if (r["parameter"], r["side"]) == ("gamma_mu", "Upper"))
    face = next((r for r in results.values() if r["parameter"] == "gamma_mu" and
                 float(r["value"]) == 3.5), None)
    loc = run.conf.target_coordinate("gamma_mu", 3.454)
    retained = run.conf.target_coordinate("gamma_mu", float(side["supported"]))
    return (side["status"] == "Unresolved" and face and face["decision"] == "Excluded"
            and retained < loc - 1e-10 and float(side["excluded"] or 3.5) > 3.454
            and not (OUT / "conditional_flank.tsv").exists())


def controls(mode, number):
    cycle = cpu()
    job = os.environ["SLURM_JOB_ID"]
    if mode == "start":
        run, points = prior_preflight()
        specs = freeze_registered(run, points)
        dispatch([r for r in specs if r["cohort"] == 1], 1, job, 799)
        terminal = False
    else:
        collect(number)
        run = Run(SOURCE)
        sides, _, results = state(run)
        stage, = read(stage_dir(number) / "accounting.tsv")
        specs = read(OUT / "anchors.tsv")
        allowed = stage["widespread_infrastructure_failure"] == "False"
        terminal = not allowed
        if not allowed:
            write(OUT / "hold.tsv", [dict(stage=number, reason="Widespread RED execution failures",
                 infrastructure_unknown=stage["infrastructure_unknown"])])
        elif number == 1:
            assert len(results) == 7 and all(int(r["pooled_total"]) == 799 for r in results.values())
            dispatch([r for r in specs if r["cohort"] == "2"], 2, job, 799)
        elif number == 2:
            extend = [r for r in specs if useful_extension(run, sides, results[r["anchor"]])]
            if extend:
                dispatch(extend, 3, job, 1599)
            elif should_run_flank(run, sides, results):
                flank = conditional_flank(run)
                if flank:
                    dispatch([flank], 4, job, 799)
                else:
                    terminal = True
            else:
                terminal = True
        elif number == 3:
            if should_run_flank(run, sides, results):
                flank = conditional_flank(run)
                if flank:
                    dispatch([flank], 4, job, 799)
                else:
                    terminal = True
            else:
                terminal = True
        elif number == 4:
            flank, = [r for r in specs if r["source_point"] == "0"]
            if useful_extension(run, sides, results[flank["anchor"]]):
                dispatch([flank], 5, job, 1599)
            else:
                terminal = True
        else:
            terminal = True
    children = resource.getrusage(resource.RUSAGE_CHILDREN)
    write(OUT / f"controller_cpu_{number:02d}.tsv", [dict(stage=number, job_id=job, cpu_seconds=cpu() - cycle,
          child_cpu_seconds=children.ru_utime + children.ru_stime)])
    if mode != "start":
        publish(run, number, terminal)


def publish(run, number, terminal):
    sides, points, results = state(run)
    before = {(r["parameter"], r["side"]): r for r in read(PREVIOUS / "endpoint_status.tsv")}
    unresolved = []
    fresh_decisions = list(results.values())
    for r in sides:
        key = r["parameter"], r["side"]
        if before[key]["status"] != "Unresolved":
            assert r["status"] == before[key]["status"]
            continue
        nearby = [s for s in fresh_decisions if (s["parameter"], s["side"]) == key]
        evidence = "; ".join(f'{float(s["value"]):.9g} ({s["decision"]}, {s["pooled_total"]} pairs)'
                             for s in nearby)
        if r["status"] == "Unresolved":
            at_domain = not r["excluded"]
            pending = [s for s in nearby if useful_extension(run, sides, s)]
            if any(int(s["pooled_total"]) == 1599 for s in pending):
                why = "Pointwise uncertainty remains at the registered precision cap"
            elif pending:
                why = "A relevant frozen anchor remains inconclusive"
            elif at_domain:
                why = "No calibrated exclusion or retention at the registered outer face"
            else:
                why = "The retained-to-excluded separation exceeds 0.02 on the registered scale"
            if (OUT / "hold.tsv").is_file():
                why += "; execution quality hold"
        else:
            why = ""
        unresolved.append(dict(r, previous_status=before[key]["status"], precision_evidence=evidence,
                               remaining_reason=why))
    assert len(sides) == 28 and len(unresolved) == 12
    confirmed = sum(not r["remaining_reason"] for r in unresolved)
    stages = sorted((OUT / "stages").glob("*/accounting.tsv"))
    accounting = [r for p in stages for r in read(p)]
    controllers = [r for p in OUT.glob("controller_cpu_*.tsv") for r in read(p)]
    pair_hours = sum(float(r["pair_core_hours"]) for r in accounting)
    preflight_hours = sum(float(r["new_cpu_seconds"]) for r in read(OUT / "pair_recovery.tsv")) / 3600
    controller_hours = sum(float(r["cpu_seconds"]) + float(r["child_cpu_seconds"]) for r in controllers) / 3600
    # Recovery processes are included in controller CPU and listed separately for attribution.
    write(OUT / "resources.tsv", [dict(paired_refit_core_hours=pair_hours, recovery_core_hours=preflight_hours,
          controller_including_recovery_core_hours=controller_hours,
          measured_core_hours=pair_hours + controller_hours,
          red_array_accounted_core_hours=sum(float(r["red_pair_core_hours"]) for r in accounting),
          submitted_new_pairs=sum(int(r["tasks"]) for r in accounting),
          verified_new_pairs=sum(int(r["verified"]) for r in accounting),
          unresolved_new_pairs=sum(int(r["unresolved"]) for r in accounting),
          unrun_new_pairs=sum(int(r["unrun"]) for r in accounting))])
    write(OUT / "round_totals.tsv", accounting)
    write(OUT / "endpoint_status.tsv", sides)
    write(OUT / "requested_endpoints.tsv", unresolved)
    write(OUT / "tested_values.tsv", points)
    write(OUT / "precision_audit.tsv", fresh_decisions)
    write(OUT / "progress.tsv", [dict(stage=number, newly_confirmed=confirmed, confirmed_of_original_17=confirmed + 5,
          still_unresolved=12 - confirmed, status="Complete" if terminal and confirmed == 12 else
          "Closed with unresolved endpoints" if terminal else "In progress", updated_utc=utc())])
    svg, table = plot(sides, points, run.conf, OUT / "panel_a_data.tsv")
    (OUT / "endpoint_figure.svg").write_text(svg + "\n")
    detail = "".join("<tr>" + "".join(f"<td>{escape(str(r[k]))}</td>" for k in
        ("parameter", "side", "status", "precision_evidence", "remaining_reason")) + "</tr>" for r in unresolved)
    document = (
        '<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width">'
        '<title>V6 three-readout endpoint precision follow-up</title>'
        '<style>body{font-family:system-ui,sans-serif;max-width:76rem;margin:2rem auto;padding:1rem;color:#172f43}'
        'table{border-collapse:collapse;width:100%}td,th{padding:.5rem;border-bottom:1px solid #cad4d9;text-align:left}'
        'small{display:block}svg{width:100%;height:auto}</style></head><body>'
        '<h1>V6 three-readout endpoint precision follow-up</h1>'
        f"<p>{confirmed} of the 12 reopened endpoint directions now meet the confirmation criteria. "
        f"{confirmed + 5} of the original 17 directions have been confirmed.</p>"
        '<p>The score combines corrected visible counts, measured death classifications and chromosome '
        'histograms under strict donor inheritance. Endpoint confirmation requires a bracket at most '
        '0.02 wide on the registered fitting scale or calibrated support reaching a fixed domain face.</p>'
        '<p>Each extended anchor preserves the original 199 observations and is classified only when '
        'the pooled and independent fresh-draw calculations give matching decisions. Failure-inclusive '
        'exact Monte Carlo bounds use nominal 95% for the pooled calculation and 97.5% for the fresh calculation '
        'at each of up to two registered looks. The resulting statements are pointwise.</p>'
        f'{svg}<table><caption>All 14 mechanism parameters</caption><thead><tr>'
        '<th>Mechanism</th><th>Joint estimate</th><th>Lower side</th><th>Upper side</th>'
        f'</tr></thead><tbody>{table}</tbody></table>'
        '<h2>Reopened endpoint directions</h2><table><thead><tr><th>Mechanism</th><th>Side</th>'
        '<th>Status</th><th>Extended anchors</th><th>Reason still open</th></tr></thead>'
        f'<tbody>{detail}</tbody></table>'
        '<p><a href="endpoint_status.tsv">Endpoint evidence</a> · <a href="precision_audit.tsv">Tail bounds</a> · '
        '<a href="domain_audit.tsv">Domain verification</a> · <a href="pair_recovery.tsv">Frozen recovery</a> · '
        '<a href="resources.tsv">CPU usage</a> · <a href="round_totals.tsv">RED accounting</a></p></body></html>\n')
    links = Links()
    links.feed(document)
    assert len(set(links.ids)) == len(links.ids) and all((OUT / p).is_file() for p in links.hrefs)
    (OUT / "REPORT.html").write_text(document)
    if terminal:
        files = [p for p in OUT.glob("*") if p.is_file() and p.suffix in (".tsv", ".html", ".svg")]
        files += [p for p in (OUT / "stages").rglob("*") if p.is_file() and p.suffix in (".tsv", ".sha256")]
        files += [p for p in (OUT / "anchors").rglob("FREEZE.sha256")]
        files += [p for p in (OUT / "recovery").rglob("recovery_pair.tsv")]
        if (OUT / "conditional_flank" / "FREEZE.sha256").is_file():
            files.append(OUT / "conditional_flank" / "FREEZE.sha256")
        batch.write_seal(OUT / "FINAL.sha256", files)
        batch.check_seal(OUT / "FINAL.sha256")
        print(f"Terminal: {confirmed + 5} of 17 confirmed and {12 - confirmed} unresolved.", flush=True)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode", choices=("launch", "start", "control", "pair"))
    cli.add_argument("number", nargs="?", default=0, type=int)
    args = cli.parse_args()
    if args.mode == "pair":
        stage = stage_dir(args.number)
        batch.check_seal(stage / "PLAN.sha256")
        idx = int(os.environ["SLURM_ARRAY_TASK_ID"])
        rows = read(stage / "task_manifest.tsv")
        assert 1 <= idx <= len(rows) and int(rows[idx - 1]["task_id"]) == idx
        task = rows[idx - 1]
        execute(OUT / "anchors" / task["anchor"], task)
        return
    OUT.mkdir(exist_ok=True)
    (OUT / "logs").mkdir(exist_ok=True)
    with locked(OUT / ".controller.lock"):
        directory = Path(__file__).resolve().parent
        if args.mode == "launch":
            assert not (OUT / "launch.tsv").exists()
            write(OUT / "code_receipt.tsv", [dict(module=n, sha256=digest(directory / n)) for n in CODE_FILES])
            job = submit("start", 0)
            write(OUT / "launch.tsv", [dict(job_id=job, qos="xxlarge", submitted_utc=utc())])
            print(f"V6 endpoint precision preflight submitted to RED as {job}.", flush=True)
        else:
            for r in read(OUT / "code_receipt.tsv"):
                assert digest(directory / r["module"]) == r["sha256"]
            controls(args.mode, args.number)


if __name__ == "__main__":
    main()

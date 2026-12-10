"""Prepare isolated V6 buffer anchors and freeze disjoint calibration stages."""

import argparse
import os
from pathlib import Path
from shutil import copyfile
import shlex
import sys

import numpy as np

import calibrate_bootstrap as batch
from bootstrap_pilot import verify_likelihood_scale
from recover_bootstrap_pairs import active_distance, review_arm
from scan import (ARCHIVES, MATERIAL_SEPARATION, ROOT, apply_fixed, digest, exact_margins,
                  fingerprint, known, read, write)
import v6_anchor
from v6_confirm_endpoints import scheduler
import v6_endpoint_route_fresh as route_worker
from v6_pair_array import locked, pair_dir
from v6_precision_followup import STATIC_FILES, archive_records, audit_observed, original_slots
import v6_precision_pairs as paired
from v6_remaining_runtime import extended_prior
from v6_seven_fresh import historical_seed_index, preflight
from v6_seven_recovery import validate_result


OUT = ARCHIVES / "20261205_v6_anchor_rotation_01"
PREVIOUS = ARCHIVES / "20261205_v6_v7_reference_01"
ROUTES = ARCHIVES / "20261205_v6_endpoint_routes_01"
PRECISION = ARCHIVES / "20261204_v6_precision_followup_01"
REMAINING = ARCHIVES / "20261204_v6_remaining_confirmation_01"
PARAMETER = "buffer_smax"
ROOT_SEED = 2046120504
SEED_BATCH = 20000
MAX_NEW = 16000
MODULE = "v6_anchor_rotation.py"
OBSERVED = {1: (.865, (.86, .87)), 2: (.885, (.88, .89))}
OBSERVED_START_CAP = 4
STAGES = ((ROUTES, "precision_audit.tsv"), (PRECISION, "precision_audit.tsv"),
          (REMAINING, "precision_audit.tsv"))


def stage_dir(number):
    return OUT / "stages" / f"stage_{number:02d}"


def observed_anchor(number):
    value, _ = OBSERVED[number]
    return OUT / "observed" / f"buffer_smax_{int(round(value * 1000)):04d}"


def registered_point(parameter, coordinate):
    row, = [row for row in read(PREVIOUS / "tested_values.tsv")
            if row["parameter"] == parameter and abs(float(row["coordinate"])-coordinate) < 1e-12]
    return row


def registry_path(packet):
    path = (ARCHIVES / packet).resolve()
    assert path.is_relative_to(ARCHIVES.resolve()), packet
    return path


def physical_observed(packet):
    root = registry_path(packet)
    if any(name == "observed/attempts.tsv" for _, name in batch.seal(root / "FREEZE.sha256")):
        return root
    for directory, ledger in STAGES:
        for row in read(directory / ledger):
            if root == directory / "anchors" / row["anchor"]:
                assert digest(root / "FREEZE.sha256") == row["input_sha256"]
                original = registry_path(row["packet"])
                assert digest(original / "FREEZE.sha256") == row["source_sha256"]
                hashes = {name: sha for sha, name in batch.seal(original / "FREEZE.sha256")}
                assert all(digest(root / filename) == hashes[filename] for filename in STATIC_FILES)
                return original
    raise ValueError(f"No sealed measured-data generator for {packet}")


def manifest_observed():
    """Return the two new measured-data targets and their four immutable continuation flanks."""
    batch.check_seal(PREVIOUS / "FINAL.sha256")
    prior = read(PREVIOUS / "tested_values.tsv")
    rows = []
    for number, (value, neighbors) in OBSERVED.items():
        assert not any(row["parameter"] == PARAMETER and abs(float(row["coordinate"])-value) < 1e-12
                       for row in prior)
        for direction, coordinate in zip(("Lower", "Upper"), neighbors):
            point = registered_point(PARAMETER, coordinate)
            registered = registry_path(point["packet"])
            anchor = physical_observed(point["packet"])
            hashes = {name: sha for sha, name in batch.seal(anchor / "FREEZE.sha256")}
            frozen_vectors = {name: sha for sha, name in batch.seal(registered / "FREEZE.sha256")}
            assert frozen_vectors["generator_vectors.tsv"] == hashes["generator_vectors.tsv"]
            source = registered
            if (source / "generator_vectors.tsv").is_file():
                assert digest(source / "generator_vectors.tsv") == hashes["generator_vectors.tsv"]
            rows.append(dict(anchor=number, parameter=PARAMETER, value=value, coordinate=value,
                             flank=direction, flank_coordinate=coordinate,
                             flank_value=point["value"], registered_packet=point["packet"],
                             source_packet=str(anchor.relative_to(ARCHIVES)),
                             vector_packet=str(source.relative_to(ARCHIVES)),
                             registered_sha256=digest(registered / "FREEZE.sha256"),
                             source_sha256=digest(anchor / "FREEZE.sha256"),
                             vector_sha256=hashes["generator_vectors.tsv"]))
    return rows


def freeze_observed():
    folder = OUT / "observed"
    manifest, seal = folder / "flank_manifest.tsv", folder / "PLAN.sha256"
    with locked(folder / ".manifest.lock"):
        expected = manifest_observed()
        if seal.is_file():
            batch.check_seal(seal)
            assert read(manifest) == [{k: str(v) for k,v in row.items()} for row in expected]
        else:
            write(manifest, expected)
            batch.write_seal(seal, [manifest])
        return read(manifest)


def observed_point(number):
    """Return a qualified zero-history packet for the requested stage."""
    dest = observed_anchor(number)
    seal = dest / "FREEZE.sha256"
    if not seal.is_file():
        return None
    batch.check_seal(seal)
    status, = read(dest / "observed_status.tsv")
    if status["status"] != "Verified":
        return None
    return dict(parameter=PARAMETER, value=float(status["value"]), coordinate=float(status["coordinate"]),
                packet=str(dest.relative_to(ARCHIVES)), observed_statistic=float(status["observed_statistic"]),
                observed_seal_sha256=digest(seal), inherited_slots=0)


def support(run, vector):
    return " ".join(f"{value:x}" for value in fingerprint(run.model, run.conf.unmap(vector)[0]))


def observed_start_banks(run, rows, value):
    """Replay each physical neighbor before constructing the directed start banks."""
    fixed = run.conf.constraints(PARAMETER, value)
    vectors, evidence = [], []
    for row in rows:
        registered = registry_path(row["registered_packet"])
        source = registry_path(row["source_packet"])
        vector_path = registry_path(row["vector_packet"]) / "generator_vectors.tsv"
        assert digest(registered / "FREEZE.sha256") == row["registered_sha256"]
        assert digest(source / "FREEZE.sha256") == row["source_sha256"]
        assert digest(vector_path) == row["vector_sha256"]
        replay = audit_observed(source, run, PARAMETER, float(row["flank_value"]))
        vector, = read(vector_path)
        vector = apply_fixed(run.conf.vector(vector), fixed)
        exact = float(min(exact_margins(run.model, run.conf.unmap(vector)[0])))
        vectors.append((f'{row["flank"]} archived flank', vector))
        evidence.append(dict(flank=row["flank"], coordinate=row["flank_coordinate"],
                             observed_statistic=replay["observed_statistic"], projected_supply_margin=exact,
                             source_sha256=row["source_sha256"],
                             projected_native_support=support(run, vector)))
    base = apply_fixed(run.baseline_x(), fixed)
    domain_margin = float(min(exact_margins(run.model, run.conf.unmap(base)[0])))
    evidence.append(dict(flank="Unrestricted baseline", coordinate="", observed_statistic=0.,
                         projected_supply_margin=domain_margin, source_sha256="",
                         projected_native_support=support(run, base)))
    lower, upper = vectors
    baseline = ("Projected unrestricted joint fit", base)
    backups = known(run.conf)
    return ([lower, upper, baseline, *backups], [upper, lower, baseline, *backups],
            [baseline, lower, upper, *backups], [*backups, baseline, upper, lower]), evidence


def prepare_observed(number):
    """Authorized worker entry point for the two independently qualified observed anchors."""
    value, _ = OBSERVED[number]
    folder = OUT / "observed"
    batch.check_seal(folder / "PLAN.sha256")
    dest = observed_anchor(number)
    with locked(folder / "locks" / f"{number}.lock"):
        if (dest / "FREEZE.sha256").is_file():
            batch.check_seal(dest / "FREEZE.sha256")
            return observed_point(number)
        run = v6_anchor.Run(v6_anchor.SOURCE)
        preflight(run)
        rows = [row for row in read(folder / "flank_manifest.tsv") if int(row["anchor"]) == number]
        assert len(rows) == 2 and {row["flank"] for row in rows} == {"Lower", "Upper"}
        assert all(float(row["value"]) == value and float(row["coordinate"]) == value for row in rows)
        banks, flank_checks = observed_start_banks(run, rows, value)
        write(dest / "flank_replay.tsv", flank_checks)
        fixed, baseline = run.conf.constraints(PARAMETER, value), run.baseline_x()
        baseline_row, = read(v6_anchor.SOURCE / "baseline.tsv")
        search = dest / "observed"
        agreed = []
        for step, bank in enumerate(banks[:OBSERVED_START_CAP]):
            records = read(search / "attempts.tsv")
            _, agreed = review_arm(run, records, fixed)
            if len(agreed) >= 2 and len(records) >= 3:
                break
            starts = [run.start(row) for row in records if row["start_" + run.conf.names[0]]]
            run.execute(search, f"v6_rotation_{number:02d}_{step + 1}", PARAMETER, value, bank, starts, step)
        records = read(search / "attempts.tsv")
        floor, agreed = review_arm(run, records, fixed)
        replayed_starts = []
        for i, row in enumerate(records):
            if not row["start_" + run.conf.names[0]]:
                continue
            x = run.start(row)
            assert np.array_equal(x, apply_fixed(x, fixed))
            margin = float(min(exact_margins(run.model, run.conf.unmap(x)[0])))
            assert margin >= 0
            replayed_starts.append(dict(attempt=row["attempt"], source=row["source"], minimum_margin=margin,
                                        start_native_support=support(run, x),
                                        endpoint_native_support=row["native_support"]))
            assert all(active_distance(run.conf, x, run.start(prior), fixed) > MATERIAL_SEPARATION
                       for prior in records[:i] if prior["start_" + run.conf.names[0]])
        write(dest / "observed_start_replay.tsv", replayed_starts)
        assert len(records) <= OBSERVED_START_CAP
        baseline_loss = float(baseline_row["selected_loss"])
        improves = bool(floor and float(floor["loss"]) < baseline_loss - 1e-6)
        receipt = dict(parameter=PARAMETER, fixed_value=value, qualifying_starts=len(agreed),
                       feasible_floor=floor["loss"] if floor else "", baseline=baseline_loss)
        status = dict(parameter=PARAMETER, value=value, coordinate=value, status="Unresolved",
                      observed_statistic="", attempted_starts=len(records), qualifying_starts=len(agreed),
                      reason="Restricted floor improves baseline" if improves else "Fewer than two agreeing qualified starts")
        if len(agreed) >= 2 and not improves:
            for qualified in agreed[:2]:
                x = run.conf.vector(qualified)
                check, _ = run.accept(x, run.start(qualified), fixed, PARAMETER, value, qualified["attempt"],
                                      "Sealed restricted endpoint", "Replay", {}, saved=qualified)
                assert check["outcome"] == "qualified"
            selected = agreed[0]
            x = run.conf.vector(selected)
            independent, rise = verify_likelihood_scale(run.model, baseline, x, run.conf)
            assert rise >= -1e-6 and abs(independent-rise) < 2e-7
            write(dest / "anchors.tsv", [dict(parameter=PARAMETER, fixed_value=value, attempt=selected["attempt"],
                  observed_statistic=max(0., rise), observed_signed_rise=rise, independent_likelihood_rise=independent,
                  observed_restricted_J=selected["loss"], frozen_log_count_scale=selected["sigma"])])
            write(dest / "generator_vectors.tsv", [dict(parameter=PARAMETER,
                  **{f"x_{name}": coordinate for name, coordinate in zip(run.conf.names, x)})])
            write(dest / "baseline_vector.tsv", [{f"x_{name}": coordinate
                                                  for name, coordinate in zip(run.conf.names, baseline)}])
            status.update(status="Verified", reason="Passed native optimization and independent replay",
                          observed_statistic=max(0., rise))
        write(dest / "observed_receipt.tsv", [receipt])
        write(dest / "observed_status.tsv", [status])
        batch.write_seal(dest / "FREEZE.sha256", list(dest.rglob("*.tsv")))
        return observed_point(number)


def recovery_overlays(records, slots, source, overlays):
    """Replay approved same-draw archive amendments from the supported sealed layouts."""
    by_id = {int(row["replicate"]): row for row in records}
    amendments = []
    for folder in overlays:
        batch.check_seal(folder / "COLLECT.sha256")
        accounting, = read(folder / "accounting.tsv")
        assert accounting["quality_pass"] == "True"
        for summary in read(folder / "recovery_results.tsv"):
            if (summary["source_archive"], summary["source_anchor"]) != (source.parents[1].name, source.name):
                continue
            if summary["new_status"] != "verified":
                continue
            index = int(summary["replicate"])
            old = by_id[index]
            pair = pair_dir(folder / source.name, summary["parameter"], index)
            layouts = (("V7_RECOVERY.sha256", "v7_pair.tsv"), ("ROUTE.sha256", "route_pair.tsv"),
                       ("RECEIPT.sha256", "recovery_pair.tsv"))
            seal, payload = next((pair / seal, pair / row) for seal, row in layouts if (pair / seal).is_file())
            batch.check_seal(seal)
            result, = read(payload)
            validate_result(result, read(pair / "nesting_receipts.tsv"))
            assert old["status"] == "unresolved" and result["status"] == "verified"
            assert (result["parameter"], result["fixed_value"], result["seed"]) == (
                old["parameter"], old["fixed_value"], old["seed"])
            assert (result["seed"], int(result["replicate"])) == (slots[index-1]["seed"], index)
            assert result["seed"] == summary["seed"] and float(result["statistic"]) == float(summary["statistic"])
            assert result["observations_sha256"] == old["observations_sha256"] == summary["observations_sha256"]
            assert digest(pair / "observations.tsv") == summary["file_sha256"]
            by_id[index] = {key: result[key] for key in old}
            amendments.append(dict(replicate=index, seed=result["seed"], statistic=result["statistic"],
                                   observations_sha256=result["observations_sha256"], seal_sha256=digest(seal)))
    return [by_id[i] for i in sorted(by_id)], amendments


def reference_p_mis_archive():
    """Frozen pre-recovery 1599-pair .81 anchor and the approved amendments."""
    label = "a81_p_mis_base_lower"
    base, = [row for row in read(REMAINING / "precision_audit.tsv") if row["anchor"] == label]
    early = ARCHIVES / "20261205_v6_seven_confirmation_01"
    archives = (early / "recovery/stage_01",)
    return (REMAINING, label, base), archives


def seed_rows(name, number, initial, count):
    assert 1 <= number <= 999 and initial + count < SEED_BATCH
    for j in range(initial + 1, initial + count + 1):
        entropy = [ROOT_SEED, SEED_BATCH, number, j]
        yield dict(parameter=name, root_seed=ROOT_SEED, batch_size=SEED_BATCH, anchor_code=number,
                   replicate=j, seed=ROOT_SEED * 100000000 + number * SEED_BATCH + j,
                   rng="PCG64 via NumPy SeedSequence", state_sha256=batch.state_hash(entropy))


def freeze(run, point, side, number, phase, count, archived=None, overlays=()):
    """Prepare an independent stage using a zero, 199, or 1599 original-pair prefix."""
    assert (phase == "Screening" and count == 600) or (phase == "Confirmation" and 0 < count <= MAX_NEW)
    name, value, coordinate = point["parameter"], float(point["value"]), float(point["coordinate"])
    assert abs(run.conf.target_coordinate(name, value)-coordinate) < 1e-12
    source = registry_path(point["packet"])
    batch.check_seal(source / "FREEZE.sha256")
    if source.is_relative_to(OUT.resolve()):
        matches = [i for i in OBSERVED if observed_anchor(i).resolve() == source]
        assert len(matches) == 1
        frozen = observed_point(matches[0])
        assert frozen is not None and (frozen["parameter"], frozen["value"], frozen["coordinate"]) == (
            name, value, coordinate)
        assert point.get("observed_seal_sha256", frozen["observed_seal_sha256"]) == frozen["observed_seal_sha256"]
        assert archived is None and not overlays
        generator, slots, prior = source, [], []
    elif archived is not None:
        directory, label, expected = archived
        assert source == directory / "anchors" / label
        generator, slots, prior = extended_prior(source, expected, directory, label, name)
    else:
        assert not overlays
        generator = source
        slots = original_slots(source, name)
        prior = archive_records(source, name, slots)
    prior, amendments = recovery_overlays(prior, slots, source, overlays)
    inherited = len(slots)
    assert inherited in (0, 199, 1599)
    verified = sum(row["status"] == "verified" for row in prior)
    replayed = audit_observed(generator, run, name, value, domain=side if coordinate in (0, 1) else "")
    anchor = f"a{number:02d}_{name}_{side.lower()}"
    dest = OUT / "anchors" / anchor
    ready = read(dest / "prepared.tsv")
    source_sha = digest(source / "FREEZE.sha256")
    expected = dict(anchor=anchor, parameter=name, side=side, value=value, coordinate=coordinate, phase=phase,
                    stage=number, draws=count, inherited_slots=inherited, total=inherited + count,
                    packet=point["packet"], source_sha256=source_sha,
                    cohort_scope="One fixed fresh cohort" if inherited == 0 else "Held historical and fresh cohorts",
                    prior_verified=verified)
    if ready:
        row, = ready
        batch.check_seal(dest / "FREEZE.sha256")
        assert digest(dest / "FREEZE.sha256") == row["input_sha256"]
        assert all(row[key] == str(val) for key, val in expected.items())
        if amendments:
            assert read(dest / "recovery_overlay.tsv") == [{k: str(v) for k,v in row.items()} for row in amendments]
        return row
    seen = historical_seed_index()
    for root in (ROUTES, PREVIOUS, OUT):
        for file in root.glob("anchors/*/seed_manifest.tsv"):
            if file.parent != dest:
                for row in read(file):
                    seen["seed"].add(row["seed"])
                    seen["state_sha256"].add(row["state_sha256"])
    new = list(seed_rows(name, number, inherited, count))
    for key in ("seed", "state_sha256"):
        assert len({str(row[key]) for row in new}) == count
        assert not any(str(row[key]) in seen[key] for row in new)
    dest.mkdir(parents=True, exist_ok=True)
    files = []
    for filename in STATIC_FILES:
        assert digest(source / filename) == digest(generator / filename)
        copyfile(generator / filename, dest / filename)
        files.append(dest / filename)
    tables = {"seed_manifest.tsv": [*slots, *new], "generator_replay.tsv": [replayed],
              "prior_failure_count.tsv": [dict(failed=inherited-verified)],
              "parent_evidence.tsv": [dict(packet=point["packet"], seal_sha256=source_sha,
                  inherited_slots=inherited, pilot_draws_inherited=0, cohort_scope=expected["cohort_scope"])]}
    if prior:
        tables["prior_pairs.tsv"] = prior
    if amendments:
        tables["recovery_overlay.tsv"] = amendments
    for filename, rows in tables.items():
        write(dest / filename, rows)
        files.append(dest / filename)
    batch.write_seal(dest / "FREEZE.sha256", files)
    prepared = dict(expected, input_sha256=digest(dest / "FREEZE.sha256"))
    write(dest / "prepared.tsv", [prepared])
    return prepared


def submit(mode, number, count=0, after=""):
    """Retain the site QOS ceiling and request one unthrottled array."""
    assert mode in ("pair", "control", "observed") and 0 <= count <= MAX_NEW
    assert (mode == "pair") == bool(count)
    tag = f"v6-rotate-1205-{mode}-{number:02d}"
    assert not scheduler("squeue", "--name", tag, "-h", "-o", "%F")
    root = Path(os.environ["V6_ROOT"])
    command = [sys.executable, "-Bu", str(Path(__file__).with_name(MODULE)), mode, str(number)]
    shell = (f"set -e; export V6_ROOT={shlex.quote(str(root))}; "
             f"source {shlex.quote(str(root / 'ops/runtime.sh'))}; exec {shlex.join(command)}")
    logs = OUT / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    args = ["--parsable", "--account=tao.li2", "--partition=red", "--qos=xxlarge", "--ntasks=1",
            "--cpus-per-task=1", "--mem=2G" if count else "--mem=4G", "--time=12:00:00",
            "--chdir", str(ROOT), "--job-name", tag, "--open-mode=append",
            "--output", str(logs / (tag + ("-%A_%a.out" if count else "-%j.out")))]
    if count:
        args.append(f"--array=1-{count}")
    if after:
        args.append(f"--dependency=afterany:{after}")
    job = scheduler("sbatch", *args, f"--wrap={shell}").split(";")[0]
    assert job.isdigit()
    return job


def bind_worker():
    route_worker.OUT = OUT
    route_worker.SEALED = PREVIOUS
    route_worker.ROOT_SEED = ROOT_SEED
    route_worker.MODULE = MODULE
    route_worker.submit = submit


def stage_tasks(spec):
    bind_worker()
    return route_worker.stage_tasks(spec)


def run_pair(number):
    """Use the older accepted pair solver with the same screen and confirmation failure ceilings."""
    bind_worker()
    spec, = read(stage_dir(number) / "anchors.tsv")
    ordinary = paired.admit
    if spec["phase"] == "Screening" and int(spec["inherited_slots"]) == 0:
        def screen_gate(path, task, state=None):
            # This field is used only to choose the established 40-failure admission ceiling.
            return ordinary(path, dict(task, total=799), state)
        paired.admit = screen_gate
    try:
        return route_worker.run_pair(number)
    finally:
        paired.admit = ordinary


def collect(number):
    bind_worker()
    return route_worker.collect(number)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("manifest-observed", "freeze-observed", "observed", "pair", "control"))
    parser.add_argument("stage", type=int, nargs="?", default=1)
    args = parser.parse_args()
    if args.mode == "manifest-observed":
        print(f"Verified {len(manifest_observed())} original V6 flanks without optimization.")
    elif args.mode == "freeze-observed":
        print(f"Froze {len(freeze_observed())} original V6 flank receipts.")
    elif args.mode == "observed":
        print(prepare_observed(args.stage), flush=True)
    elif args.mode == "pair":
        run_pair(args.stage)
    else:
        collect(args.stage)

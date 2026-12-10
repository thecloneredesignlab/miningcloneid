"""Validate the V6 mu_hp history and provide an isolated fixed-array runtime."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory
from time import perf_counter

import calibrate_bootstrap as batch
from scan import ARCHIVES, Run, cpu, digest, read, write
from v6_endpoint_route_fresh import apply_receipts
from v6_pair_array import ArrayRefits, locked, pair_dir
from v6_precision_followup import STATIC_FILES, audit_observed, utc
from v6_precision_pairs import precision
from v6_remaining_runtime import extended_prior
from v6_seven_fresh import historical_seed_index, preflight
from v6_sides import SOURCE
from v6_target_recovery import accounting


OUT = ARCHIVES / "20261205_v6_mu_hp_24000_preflight_01"
RAW = ARCHIVES / "20261204_v6_remaining_confirmation_01"
EARLY = ARCHIVES / "20261205_v6_seven_confirmation_01"
LATE = ARCHIVES / "20261205_v6_endpoint_routes_01"
ANCHOR = "a41_mu_hp_upper"
NAME = "mu_hp"
VALUE = .013357534496023586
COORDINATE = .24
PRIOR = 1599
NEW = 24000
TOTAL = PRIOR + NEW
ROOT_SEED = 2046120505
FIXTURE_SEED = 2046120599
SHARD = 256
GATES = ("scientific_pass", "technical_pass", "independent_pass")
HEADER = b"slot\treplicate\tseed\tstate_sha256\n"
AMD = (275, 309, 718, 1270, 1289, 1417, 1474, 731)


def sealed_child(final, child):
    entered = {name: h for h, name in batch.seal(final)}
    assert entered[str(child.relative_to(final.parent))] == digest(child)
    batch.check_seal(child)


def archived_inputs():
    """Authenticate all physical prior pairs and the exactly eight accepted overlays."""
    began = perf_counter()
    generator_owner = RAW / "anchors" / ANCHOR
    spec, = [r for r in read(RAW / "precision_audit.tsv") if r["anchor"] == ANCHOR]
    assert (spec["parameter"], float(spec["value"]), int(spec["pooled_total"])) == (NAME, VALUE, PRIOR)
    assert abs(float(spec["coordinate"]) - COORDINATE) < 1e-12
    generator, slots, original = extended_prior(generator_owner, spec, RAW, ANCHOR, NAME)
    assert len(slots) == len(original) == len({r["seed"] for r in slots}) == PRIOR
    assert len({row["state_sha256"] for row in slots}) == PRIOR
    assert all((a["seed"], a["replicate"], a["parameter"]) ==
               (b["seed"], b["replicate"], b["parameter"]) for a, b in zip(slots, original))
    overlays = tuple(path / "recovery/stage_01" for path in (EARLY, LATE))
    for archive, stage in zip((EARLY, LATE), overlays):
        sealed_child(archive / "FINAL.sha256", stage / "COLLECT.sha256")
    records, amendments = apply_receipts(original, slots, generator_owner, overlays)
    assert [r["replicate"] for r in amendments] == list(AMD)
    existing_changed = [int(r["replicate"]) for old, r in zip(original, records) if old != r]
    assert sorted(AMD) == existing_changed
    status = Counter(row["status"] for row in records)
    assert status == {"verified": PRIOR}
    at = float(spec["observed_statistic"])
    prior_stats = precision({i: r for i, r in enumerate(original, 1)}, PRIOR, at, 199)
    stats = precision({i: r for i, r in enumerate(records, 1)}, PRIOR, at, 199)
    assert (stats["pooled_exceedances"], stats["fresh_exceedances"]) == (72, 62)
    last = records[730]
    assert last["replicate"] == "731" and float(last["statistic"]) > at
    receipt = dict(parameter=NAME, value=VALUE, coordinate=COORDINATE,
                   inherited=PRIOR, unique_seed_ids=len({r["seed"] for r in slots}),
                   unique_rng_states=len({r["state_sha256"] for r in slots}),
                   raw_verified=prior_stats["pooled_verified"], raw_unresolved=prior_stats["pooled_unresolved"],
                   amended_verified=stats["pooled_verified"], amended_unresolved=stats["pooled_unresolved"],
                   verified_amendments=len(amendments), amendment_slots=" ".join(map(str, AMD)),
                   pooled_exceedances=stats["pooled_exceedances"], fresh_exceedances=stats["fresh_exceedances"],
                   observed_statistic=at, recovered_731_statistic=last["statistic"],
                   cohort_archive=RAW.name, anchor=ANCHOR,
                   raw_archive_sha256=digest(RAW / "FINAL.sha256"),
                   anchor_seal_sha256=digest(generator_owner / "FREEZE.sha256"),
                   generator_seal_sha256=digest(generator / "FREEZE.sha256"),
                   seed_manifest_sha256=digest(generator_owner / "seed_manifest.tsv"),
                   early_overlay_sha256=digest(overlays[0] / "COLLECT.sha256"),
                   late_overlay_sha256=digest(overlays[1] / "COLLECT.sha256"),
                   elapsed_seconds=perf_counter()-began, timestamp_utc=utc(), status="Verified")
    return generator, slots, records, amendments, receipt


def audit_archive():
    return archived_inputs()[-1]


def slot_row(index, root=ROOT_SEED):
    assert 1 <= index <= NEW
    replicate = PRIOR + index
    entropy = [root, TOTAL, 24, replicate]
    public = root * 10000000 + replicate
    return dict(parameter=NAME, root_seed=str(root), batch_size=str(TOTAL), anchor_code="24",
                replicate=str(replicate), seed=str(public), rng="PCG64 via NumPy SeedSequence",
                state_sha256=batch.state_hash(entropy))


def slot_line(index, row):
    return (f'{index:05d}\t{int(row["replicate"]):05d}\t{row["seed"]}\t{row["state_sha256"]}\n').encode()


def seed_roots():
    roots = [ARCHIVES]
    if "V6_ROOT" in os.environ:
        sibling = Path(os.environ["V6_ROOT"]).parent / "20261127_joint_flow_support_v7_hpc_01"
        sibling = sibling / "results/synthetic_identifiability"
        assert sibling.is_dir()
        roots.append(sibling)
    return roots


def scan_seed_history(roots):
    """Check all available V6 public IDs and V6/V7 recorded RNG states."""
    seen = historical_seed_index()
    checked = set()
    for root in roots:
        scopes = [p for p in root.iterdir() if p.is_dir() and any(
            token in p.name.lower() for token in ("_v6_", "_v7_", "_joint_support_"))]
        for scope in scopes:
            for parent, dirs, files in os.walk(scope):
                dirs[:] = [name for name in dirs if name not in
                           {"pairs", "logs", "locks", "recovery", "shards", ".git", "run", "venv"}]
                for name in ("seed_manifest.tsv", "seeds.tsv", "all_seeds.tsv"):
                    if name not in files:
                        continue
                    path = (Path(parent) / name).resolve()
                    if path in checked or path.is_relative_to(OUT.resolve()):
                        continue
                    checked.add(path)
                    for row in read(path):
                        if row.get("seed"):
                            seen["seed"].add(row["seed"])
                        state = row.get("state_sha256") or row.get("rng_state_sha256")
                        if not state and row.get("entropy"):
                            state = batch.state_hash([int(n) for n in row["entropy"].split()])
                        if state:
                            seen["state_sha256"].add(state)
    return seen, len(checked)


def write_manifest(path, root, history):
    """Write fixed-width TSV rows atomically; each worker will seek to its sole row."""
    width = len(slot_line(1, slot_row(1, root)))
    pending = path.with_suffix(".tmp")
    ids, states = set(), set()
    try:
        with pending.open("wb") as stream:
            stream.write(HEADER)
            for i in range(1, NEW + 1):
                row = slot_row(i, root)
                seed, state = row["seed"], row["state_sha256"]
                assert seed not in ids and seed not in history["seed"]
                assert state not in states and state not in history["state_sha256"]
                ids.add(seed)
                states.add(state)
                value = slot_line(i, row)
                assert len(value) == width
                stream.write(value)
        pending.replace(path)
    finally:
        if pending.is_file():
            pending.unlink()
    return width


def read_slot(path, index, width, root=ROOT_SEED):
    """Read and authenticate one planned row without scanning the rest of the array."""
    expected = slot_row(index, root)
    with path.open("rb") as stream:
        assert stream.read(len(HEADER)) == HEADER
        stream.seek(len(HEADER) + (index - 1) * width)
        observed = stream.read(width)
    assert observed == slot_line(index, expected)
    return expected


def freeze(run, directory=OUT):
    """Prepare metadata for a possible release without drawing observations."""
    directory = Path(directory)
    with locked(directory / ".freeze.lock"):
        plan = directory / "PLAN.sha256"
        if plan.is_file():
            batch.check_seal(plan)
            return read(directory / "plan.tsv")[0]
        generator, slots, records, amendments, review = archived_inputs()
        preflight(run)
        replay = audit_observed(generator, run, NAME, VALUE)
        anchor = directory / "anchor"
        anchor.mkdir(parents=True, exist_ok=True)
        for name in STATIC_FILES:
            copyfile(generator / name, anchor / name)
        batch.write_seal(anchor / "FREEZE.sha256", [anchor / name for name in STATIC_FILES])
        history, old_manifests = scan_seed_history(seed_roots())
        for row in slots:
            history["seed"].add(row["seed"])
            history["state_sha256"].add(row["state_sha256"])
        manifest = directory / "indexed_seed_manifest.tsv"
        width = write_manifest(manifest, ROOT_SEED, history)
        spec = dict(parameter=NAME, value=VALUE, coordinate=COORDINATE,
                    inherited=PRIOR, fresh=NEW, total=TOTAL, width=width, root_seed=ROOT_SEED,
                    observed_statistic=replay["observed_statistic"],
                    historical_manifest_files=old_manifests, historical_seed_ids=len(history["seed"]),
                    historical_rng_states=len(history["state_sha256"]),
                    anchor_sha256=digest(anchor / "FREEZE.sha256"), runtime_sha256=digest(Path(__file__)),
                    source_archive_sha256=review["raw_archive_sha256"],
                    source_early_overlay_sha256=review["early_overlay_sha256"],
                    source_late_overlay_sha256=review["late_overlay_sha256"])
        tables = {"plan.tsv": [spec], "archived_seed_manifest.tsv": slots, "prior_pairs.tsv": records,
                  "recovery_overlay.tsv": amendments, "history_audit.tsv": [review],
                  "observed_replay.tsv": [replay]}
        for name, rows in tables.items():
            write(directory / name, rows)
        batch.write_seal(plan, [directory / name for name in tables] + [manifest, anchor / "FREEZE.sha256"])
        return spec


def seal_release(evidence, directory=OUT):
    """Record the controller's independent release approvals; never submit Slurm work."""
    directory = Path(directory)
    with locked(directory / ".release.lock"):
        plan = directory / "PLAN.sha256"
        batch.check_seal(plan)
        assert all(str(evidence[key]) == "True" for key in GATES)
        assert int(evidence["new_pairs"]) == NEW
        row = dict(evidence, plan_sha256=digest(plan))
        release = directory / "release.tsv"
        seal = directory / "RELEASE.sha256"
        if seal.is_file():
            batch.check_seal(seal)
            assert read(release) == [{key: str(value) for key, value in row.items()}]
        else:
            write(release, [row])
            batch.write_seal(seal, [release, plan])
        return row


def worker_inputs(directory, index):
    """Verify constant-size release and model inputs and seek only the worker's seed row."""
    release = directory / "RELEASE.sha256"
    if not release.is_file():
        raise RuntimeError("The fixed calibration is not released")
    batch.check_seal(release)
    plan = directory / "PLAN.sha256"
    entry, = read(directory / "release.tsv")
    assert entry["plan_sha256"] == digest(plan)
    assert all(entry[key] == "True" for key in GATES) and int(entry["new_pairs"]) == NEW
    files = {name: sha for sha, name in batch.seal(plan)}
    for name in ("plan.tsv", "anchor/FREEZE.sha256"):
        assert digest(directory / name) == files[name]
    spec, = read(directory / "plan.tsv")
    assert spec["runtime_sha256"] == digest(Path(__file__))
    assert (spec["parameter"], float(spec["value"]), float(spec["coordinate"])) == (NAME, VALUE, COORDINATE)
    assert tuple(int(spec[key]) for key in ("inherited", "fresh", "total", "root_seed")) == (
        PRIOR, NEW, TOTAL, ROOT_SEED)
    anchor = directory / "anchor"
    assert digest(anchor / "FREEZE.sha256") == spec["anchor_sha256"]
    batch.check_seal(anchor / "FREEZE.sha256")
    slot = read_slot(directory / "indexed_seed_manifest.tsv", index, int(spec["width"]))
    return anchor, slot


def slot_location(directory, index):
    shard = (index - 1) // SHARD
    bucket = directory / "shards" / f"shard_{shard:03d}"
    return bucket, pair_dir(bucket, NAME, PRIOR + index)


def complete_slot(directory, index, callback):
    """Use a sharded per-index lock and publish one atomic terminal receipt."""
    bucket, place = slot_location(directory, index)
    with locked(bucket / "locks" / f"{index:05d}.lock"):
        seal = place / "PAIR.sha256"
        if seal.is_file():
            batch.check_seal(seal)
            return False
        place.mkdir(parents=True, exist_ok=True)
        callback(bucket, place)
        files = [p for p in place.iterdir() if p.is_file() and p.suffix == ".tsv"]
        batch.write_seal(seal, files)
        return True


def validated_pair(bucket, place, slot):
    result, = read(place / "pair.tsv")
    assert (result["seed"], result["replicate"], result["parameter"], float(result["fixed_value"])) == (
        slot["seed"], slot["replicate"], NAME, VALUE)
    batch.pair_receipt(bucket, result)
    return result


def run_pair(directory=OUT, index=None):
    directory = Path(directory)
    if index is None:
        index = int(os.environ["SLURM_ARRAY_TASK_ID"])
    assert 1 <= index <= NEW
    assert all(os.environ.get(key) == "1" for key in (
        "SLURM_CPUS_PER_TASK", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"))
    anchor, slot = worker_inputs(directory, index)

    def work(bucket, place):
        begin = cpu()
        start = place / "attempt_started.tsv"
        if start.is_file():
            assert read(start)[0]["seed"] == slot["seed"]
        else:
            write(start, [dict(seed=slot["seed"], task_id=index, timestamp_utc=utc())])
        try:
            if not (place / "pair.tsv").is_file():
                fit = ArrayRefits(anchor, NAME)
                assert fit.value == VALUE
                fit.pair(slot, place)
            result = validated_pair(bucket, place, slot)
            write(place / "execution.tsv", [dict(seed=slot["seed"], replicate=slot["replicate"],
                  status=result["status"], worker_cpu_seconds=cpu()-begin, timestamp_utc=utc())])
        except Exception as error:
            write(place / "technical_failure.tsv", [dict(seed=slot["seed"], task_id=index,
                  error_type=type(error).__name__, timestamp_utc=utc())], append=True)
            raise

    return complete_slot(directory, index, work)


def collect(directory=OUT):
    """Collect all terminal slots. Every missing numerical result remains unknown."""
    directory = Path(directory)
    with locked(directory / ".collect.lock"):
        seal = directory / "COLLECT.sha256"
        if seal.is_file():
            batch.check_seal(seal)
            return read(directory / "anchor_result.tsv")[0]
        batch.check_seal(directory / "PLAN.sha256")
        batch.check_seal(directory / "RELEASE.sha256")
        job, = read(directory / "submission.tsv")
        assert int(job["tasks"]) == NEW
        charge = accounting(directory, job["array"], NEW)
        spec, = read(directory / "plan.tsv")
        prior = {int(r["replicate"]): r for r in read(directory / "prior_pairs.tsv")}
        assert set(prior) == set(range(1, PRIOR+1)) and all(r["status"] == "verified" for r in prior.values())
        dispositions = []
        for index in range(1, NEW+1):
            slot = read_slot(directory / "indexed_seed_manifest.tsv", index, int(spec["width"]))
            bucket, place = slot_location(directory, index)
            sealed = place / "PAIR.sha256"
            status, reason, receipt = "unrun", "No worker start receipt", ""
            if sealed.is_file():
                batch.check_seal(sealed)
                row = validated_pair(bucket, place, slot)
                status, reason, receipt = row["status"], row["reason"], digest(sealed)
                prior[PRIOR+index] = row
            elif (place / "attempt_started.tsv").is_file():
                status, reason = "unresolved", "No sealed terminal fit receipt"
                prior[PRIOR+index] = dict(status=status)
            dispositions.append(dict(task_id=index, replicate=slot["replicate"], seed=slot["seed"],
                                     status=status, reason=reason, pair_seal_sha256=receipt))
        summary = precision(prior, TOTAL, float(spec["observed_statistic"]), PRIOR)
        result = dict(parameter=NAME, value=VALUE, coordinate=COORDINATE, **summary)
        write(directory / "pair_dispositions.tsv", dispositions)
        write(directory / "anchor_result.tsv", [result])
        charge.update(numerical_unresolved=summary["fresh_unresolved"], unrun=summary["fresh_unrun"],
                      verified=summary["fresh_verified"])
        write(directory / "accounting.tsv", [charge])
        batch.write_seal(seal, [directory / name for name in ("PLAN.sha256", "RELEASE.sha256", "submission.tsv",
            "slurm_accounting.tsv", "accounting.tsv", "pair_dispositions.tsv", "anchor_result.tsv")])
        return result


def fixture_selftest():
    """Exercise the full 24,000-entry index and receipt machinery without simulation."""
    started = perf_counter()
    history, old_manifests = scan_seed_history(seed_roots())
    with TemporaryDirectory(prefix="mu24000-fixture-") as tmp:
        directory = Path(tmp)
        manifest = directory / "fixture_index.tsv"
        width = write_manifest(manifest, FIXTURE_SEED, history)
        assert manifest.stat().st_size == len(HEADER)+NEW*width
        blocked_path = directory / "collision_index.tsv"
        blocked_seed = slot_row(1, FIXTURE_SEED)["seed"]
        try:
            write_manifest(blocked_path, FIXTURE_SEED, {"seed": {blocked_seed}, "state_sha256": set()})
        except AssertionError:
            assert not blocked_path.exists() and not blocked_path.with_suffix(".tmp").exists()
        else:
            raise AssertionError("A historical seed collision was accepted")
        for index in (1, 42, SHARD, SHARD+1, NEW):
            assert read_slot(manifest, index, width, FIXTURE_SEED) == slot_row(index, FIXTURE_SEED)
        with manifest.open("r+b") as stream:
            stream.seek(len(HEADER) + (42-1)*width)
            stream.write(b"9")
        try:
            read_slot(manifest, 42, width, FIXTURE_SEED)
        except AssertionError:
            pass
        else:
            raise AssertionError("An altered seed slot was accepted")
        assert read_slot(manifest, NEW, width, FIXTURE_SEED) == slot_row(NEW, FIXTURE_SEED)
        try:
            worker_inputs(directory, 1)
        except RuntimeError:
            pass
        else:
            raise AssertionError("An unapproved worker was accepted")
        callbacks = []
        def dummy(bucket, place):
            callbacks.append(place)
            write(place / "mock_pair.tsv", [dict(status="fixture only")])
        with ThreadPoolExecutor(max_workers=2) as pool:
            duplicate = list(pool.map(lambda i: complete_slot(directory, i, dummy), (1, 1)))
        assert sorted(duplicate) == [False, True] and len(callbacks) == 1
        assert complete_slot(directory, NEW, dummy) and len(callbacks) == 2
        assert slot_location(directory, 1)[0] != slot_location(directory, NEW)[0]
        try:
            complete_slot(directory, 2, lambda *_: (_ for _ in ()).throw(RuntimeError("fixture")))
        except RuntimeError:
            pass
        else:
            raise AssertionError("A partial fixture was unexpectedly sealed")
        assert complete_slot(directory, 2, dummy) and not complete_slot(directory, 2, dummy)
        assert all((place / "PAIR.sha256").is_file() for place in callbacks)
        good = {i: dict(status="verified", statistic=0.) for i in range(1, 100)}
        good[PRIOR+1] = dict(status="unresolved")
        result = precision(good, TOTAL, 1., PRIOR)
        assert result["fresh_total"] == NEW and result["fresh_unrun"] == NEW-1
        assert result["fresh_unresolved"] == 1 and result["fresh_add_one_upper"] == 1.
        fixture_bytes = manifest.stat().st_size
    return dict(test="Scalable fixed-array fixture", fresh_slots=NEW, shard_size=SHARD, slot_bytes=width,
                index_file_bytes=fixture_bytes, max_worker_index_bytes=len(HEADER)+width,
                history_manifest_files=old_manifests, historical_seed_ids=len(history["seed"]),
                historical_rng_states=len(history["state_sha256"]), fixed_slot_integrity=True,
                global_seed_collision_check=True, atomic_terminal_receipt=True, duplicate_slot_blocked=True,
                partial_resume=True, unapproved_worker_blocked=True, no_shared_admission_ledger=True,
                unknowns_preserved=True, synthetic_observations_generated=0, optimizer_calls=0,
                elapsed_seconds=perf_counter()-started, timestamp_utc=utc(), status="Passed")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode", choices=("audit", "fixture", "prepare", "pair", "collect"))
    cli.add_argument("--directory", type=Path, default=OUT)
    args = cli.parse_args()
    if args.mode in ("audit", "fixture"):
        import csv
        import sys
        receipt = audit_archive() if args.mode == "audit" else fixture_selftest()
        output = csv.DictWriter(sys.stdout, fieldnames=tuple(receipt), delimiter="\t", lineterminator="\n")
        output.writeheader()
        output.writerow(receipt)
    elif args.mode == "prepare":
        freeze(Run(SOURCE), args.directory)
    elif args.mode == "pair":
        run_pair(args.directory)
    else:
        collect(args.directory)

"""Run the approved follow-up tests for the unresolved V7 endpoint directions."""

import argparse
import fcntl
import math
import os
from pathlib import Path
import shlex
import subprocess
import sys

from records import digest, read, write
from fit import saved
from support_alpha_recovery import verify_hashes
from support_bootstrap import attempt, exact_score, load_vector, mapping, open_culture, prepare_anchor, qualified
from support_endpoints import TOL, native
from support_full_range import SLURM, anchor_catalog, apply_results, frozen_recovery, ranges_table, replay_and_seed, stage_paths
from support_o2_crit_array import collect_pairs, run_pair
from support_p_misseg_frozen_recovery import verify_archive
from support_priority_recovery_stage2 import side_key, sides
from support_priority_recovery_stage3 import replay_sides


PREVIOUS = "20261204_v7_full_range_01"
PRIMARY = (
    ("n_o_lower_precision", "n_O", "Lower", 2.3038367729004157, 1599, "range_r015_n_O_lower"),
    ("n_o_upper_new", "n_O", "Upper", 3.845, 799, ""),
    ("buffer_smax_upper_new", "buffer_smax", "Upper", 0.85, 799, ""),
)
SECONDARY = (
    ("gamma_growth_lower_edge", "gamma_growth", "Lower", 1.5, 1599, "range_r001_gamma_growth_lower"),
    ("k_o_mis_upper_new", "k_o_mis", "Upper", 4e-5, 799, ""),
    ("mu_hp_upper_new", "mu_hp", "Upper", 0.0068, 799, ""),
)
RESERVE = {
    "primary": ("buffer_smax_upper_new", "Retained",
                ("buffer_smax_upper_reserve", "buffer_smax", "Upper", 0.8695, 799, "")),
    "secondary": ("gamma_growth_lower_edge", "Excluded",
                  ("gamma_growth_lower_reserve", "gamma_growth", "Lower", 1.54, 799, "")),
}
WITNESSES = {
    "n_o_lower_precision": ("range_r011_n_O_lower", "null_attempts.tsv"),
    "gamma_growth_lower_edge": ("", "F16_w1/gamma_growth/point_00.tsv"),
}
DEFERRED = ("p_mis_base", "Lower")
MAX_PAIRS = 7992
SEED_NAMESPACE = "20261204-v7-remaining-directions-v1"


def context(root, previous=PREVIOUS):
    source, archive, stage3, _ = stage_paths(root)
    prior = source.parent / previous
    model = open_culture(source)
    base = load_vector(model, source / "F16_w1/baseline/best.tsv")
    return source, archive, stage3, prior, model, base, read(source / "F16_w1/profile_summary.tsv")


def preflight(output, source, stage3, prior, model, base, grid):
    code = Path(__file__).resolve().parent
    verify_hashes(source, stage3, code / "stage3_manifest.sha256")
    verify_archive(prior, code / "followup_prior.sha256")
    points = read(prior / "tested_values.tsv")
    endpoints = sides(model, base, grid, points)
    replay_sides(prior, endpoints)
    targets = {item[1:3] for item in (*PRIMARY, *SECONDARY)}
    if {side_key(row) for row in endpoints if row["status"] == "Unresolved"} != {*targets, DEFERRED}:
        raise ValueError("The frozen V7 direction inventory differs from the approved scope")
    if sum(item[4] for item in (*PRIMARY, *SECONDARY)) + sum(r[2][4] for r in RESERVE.values()) != MAX_PAIRS:
        raise ValueError("The plan no longer matches the approved pair total")
    (baseline_row,) = read(source / "F16_w1/baseline/best.tsv")
    baseline, error, _ = exact_score(model, base)
    _, agrees = qualified(model, read(source / "F16_w1/baseline/attempts.tsv"))
    supply = min(model.supply(base)[0])
    if not agrees or supply < 0 or abs(baseline - float(baseline_row["loss"])) > 1e-6:
        raise ValueError("The frozen unrestricted fit did not pass replay and independent-start checks")
    write(output / "baseline_replay.tsv", [dict(status="Verified", baseline=baseline,
          score_error=error, minimum_supply=supply, independent_start_agreement=agrees)])


def frozen_witness(source, model, catalog, name, original, coordinate):
    old_anchor, witness_file = WITNESSES[name]
    witness = catalog[old_anchor] / witness_file if old_anchor else source / witness_file
    fit, agrees = qualified(model, read(witness))
    x = load_vector(model, original / "generator.tsv")
    if (not agrees or max(abs(saved(model, fit) - x)) > 1e-10
            or abs(float(x[model.par.indices[read(original / "design.tsv")[0]["parameter"]]]) - coordinate) > 1e-12):
        raise ValueError(f"The archived generating fit has no matching independent-start witness: {name}")


def mu_continuation(prior, model, base, catalog, folder):
    failed = "range_r006_mu_hp_upper"
    bank_path = prior / "rounds/round_006/work" / failed / "anchors" / failed / "null_attempts.tsv"
    bank = read(bank_path)
    j = model.par.indices["mu_hp"]
    fixed = mapping(model, "mu_hp", float(bank[0]["x_mu_hp"]), base)
    starts = [load_vector(model, catalog[name] / "generator.tsv")
              for name in ("range_r007_mu_hp_upper", "range_r004_mu_hp_upper")]
    audit = folder / "mu_observed_attempts.tsv"
    if audit.exists():
        bank = read(audit)
    for i in (1, 2):
        if qualified(model, bank)[1]:
            break
        attempt(model, audit, f"Follow-up continuation {i}", fixed, [starts[i - 1], base], bank)
    fit, agrees = qualified(model, bank)
    write(audit, bank)
    result = []
    if agrees:
        x = saved(model, fit)
        loss, _, _ = exact_score(model, x)
        if abs(loss - float(fit["loss"])) <= 1e-6 and min(model.supply(x)[0]) >= 0 and x[j] == fixed[j]:
            result.append(x)
    write(folder / "mu_observed_review.tsv", [dict(parameter="mu_hp",
          value=native(model, base, "mu_hp", fixed[j]), qualified=bool(result), bootstrap_pairs=0)])
    return result


def prepare_one(source, prior, model, base, catalog, folder, spec, points, directions):
    name, parameter, side, value, total, previous_anchor = spec
    j = model.par.indices[parameter]
    natural = model.par.unpack(base)[0][model.par.slots]
    natural[j] = value
    coordinate = float(model.par.normal(natural)[j])
    if not math.isclose(native(model, base, parameter, coordinate), value, rel_tol=1e-12):
        raise ValueError(f"The declared fixed value cannot be represented: {name}")
    before = {side_key(row): row for row in directions}[(parameter, side)]
    if before["status"] != "Unresolved":
        raise ValueError(f"The approved follow-up direction has already closed: {name}")
    if before["excluded_coordinate"] != "":
        lo, hi = sorted(float(before[k]) for k in ("retained_coordinate", "excluded_coordinate"))
    else:
        lo, hi = sorted((float(before["retained_coordinate"]), 0.0 if side == "Lower" else 1.0))
    hits = [row for row in points if row["parameter"] == parameter and abs(float(row["coordinate"]) - coordinate) <= TOL]
    if previous_anchor:
        if len(hits) != 1 or hits[0]["anchor"] != previous_anchor or hits[0]["decision"] != "Inconclusive":
            raise ValueError(f"Independent calibration is not bound to the unresolved archived point: {name}")
        coordinate = float(hits[0]["coordinate"])
    elif hits or not lo < coordinate < hi:
        raise ValueError(f"The proposed new anchor already exists or is outside the active bracket: {name}")
    anchor = folder / "anchors" / name
    namespace = f"{SEED_NAMESPACE}-{name}-{total}"
    if previous_anchor:
        original = catalog[previous_anchor]
        frozen_witness(source, model, catalog, name, original, coordinate)
        replay_and_seed(source, model, original, anchor, total, namespace)
        ready = True
    else:
        starts = mu_continuation(prior, model, base, catalog, folder) if parameter == "mu_hp" else ()
        ready = prepare_anchor(model, source, anchor, parameter, value, coordinate,
                               total=total, seed_namespace=namespace, continuation_starts=starts)
    checksum = ""
    if ready:
        checksum = digest(anchor / "seeds.tsv")
        if len(read(anchor / "seeds.tsv")) != total:
            raise ValueError(f"The seed ledger does not match the approved denominator: {name}")
    row = dict(anchor=name, parameter=parameter, side=side, fixed_value=value, coordinate=coordinate,
               denominator=total, prior_anchor=previous_anchor, status="Ready" if ready else "Observed fit unresolved",
               seeds=total if ready else 0, seed_sha256=checksum)
    write(folder / "preparation.tsv", [row])
    return row


def audit_seeds(output, prior, *, older=(), max_pairs=MAX_PAIRS):
    existing = set()
    paths = [path for run in (prior, *older)
             for pattern in ("rounds/*/work/*/anchors/*/seeds.tsv", "*/*/work/*/anchors/*/seeds.tsv")
             for path in run.glob(pattern)]
    for pattern in ("2026*/anchors/*/seeds.tsv", "2026*/midpoint_*/anchors/*/seeds.tsv",
                    "2026*/new/*/anchors/*/seeds.tsv"):
        paths.extend(prior.parent.glob(pattern))
    for path in paths:
        existing.update(row["entropy"] for row in read(path))
    new = set()
    for path in output.glob("*/*/work/*/anchors/*/seeds.tsv"):
        if not path.with_name("design.tsv").is_file():
            continue
        rows = read(path)
        design, = read(path.with_name("design.tsv"))
        entropy = {row["entropy"] for row in rows}
        if (len(rows) != len(entropy) or existing.intersection(entropy) or new.intersection(entropy)
                or digest(path) != design["seed_hash"]
                or [int(row["replicate"]) for row in rows] != list(range(1, len(rows) + 1))):
            raise ValueError(f"Seed audit failed for {path.parent.name}")
        new.update(entropy)
    if len(new) > max_pairs:
        raise ValueError("The frozen seeds exceed the approved pair total")


def submit(root, output, group, stage, action, *, tasks=0, dependency="", entrypoint=__file__, job_prefix="v7-fu"):
    place = output / group / stage
    tag = f"{group}-{stage}-{action}"
    receipt = place / f"{action}_job.tsv"
    if receipt.exists():
        row, = read(receipt)
        if int(row["tasks"]) != (tasks or 1):
            raise ValueError(f"Submission receipt changed for {tag}")
        return row["job_id"]
    command = ["env", "OMP_NUM_THREADS=1", "OPENBLAS_NUM_THREADS=1", "MKL_NUM_THREADS=1",
               "NUMEXPR_NUM_THREADS=1", sys.executable, "-B", str(Path(entrypoint).resolve()), str(root),
               str(output), group, stage, action]
    log = output / "logs" / f"{tag}-{'%A_%a' if tasks else '%j'}"
    cpus = 1 if tasks else 2
    args = [str(SLURM / "sbatch"), "--parsable", "--account=tao.li2", "--partition=red", "--qos=xxlarge",
            "--time=12:00:00", "--ntasks=1", f"--cpus-per-task={cpus}", f"--chdir={root}",
            "--mem=2G" if tasks else "--mem=6G", f"--job-name={job_prefix}-{tag}",
            f"--output={log}.out", f"--error={log}.err"]
    if tasks:
        args.append(f"--array=1-{tasks}")
    if dependency:
        args.append(f"--dependency={dependency}")
    args.append("--wrap=" + shlex.join(command))
    job = subprocess.run(args, capture_output=True, text=True, check=True).stdout.strip().split(";", 1)[0]
    if not job.isdigit():
        raise ValueError(f"Slurm did not return a job ID for {tag}: {job}")
    write(receipt, [dict(job_id=job, tasks=tasks or 1, dependency=dependency)])
    print(f"{tag} submitted as {job} with {tasks or 1} tasks", flush=True)
    return job


def group_results(output, points, group):
    for stage in ("initial", "reserve"):
        place = output / group / stage
        if (place / "anchor_results.tsv").is_file():
            points = apply_results(points, read(place / "prepared.tsv"), read(place / "anchor_results.tsv"))
    return points


def prepare_stage(root, output, group, stage, model_context):
    source, archive, stage3, prior, model, base, grid = model_context
    place = output / group / stage
    if group == "primary" and stage == "initial":
        preflight(output, source, stage3, prior, model, base, grid)
    if not (output / "baseline_replay.tsv").is_file():
        raise ValueError("No verified V7 baseline has been recorded")
    points = read(prior / "tested_values.tsv")
    if stage == "reserve":
        trigger, verdict, spec = RESERVE[group]
        results = read(output / group / "initial/anchor_results.tsv")
        if not any(row["anchor"] == trigger and row["decision"] == verdict for row in results):
            raise ValueError("The reserve trigger was not met")
        points = group_results(output, points, group)
        specs = (spec,)
    else:
        specs = PRIMARY if group == "primary" else SECONDARY
    receipt = place / "prepared.tsv"
    if not receipt.is_file():
        catalog = anchor_catalog(archive, prior)
        directions = sides(model, base, grid, points)
        prepared = []
        for spec in specs:
            folder = place / "work" / spec[0]
            path = folder / "preparation.tsv"
            row = read(path)[0] if path.is_file() else prepare_one(
                source, prior, model, base, catalog, folder, spec, points, directions)
            prepared.append(row)
        write(receipt, prepared)
    prepared = read(receipt)
    audit_seeds(output, prior)
    tasks = [(row["anchor"], rep) for row in prepared if row["status"] == "Ready"
             for rep in range(1, int(row["denominator"]) + 1)]
    dependency = ""
    if tasks:
        write(place / "array_task_manifest.tsv", [dict(task_id=i, anchor=name, replicate=rep)
              for i, (name, rep) in enumerate(tasks, 1)])
        dependency = "afterany:" + submit(root, output, group, stage, "pair", tasks=len(tasks))
    submit(root, output, group, stage, "collect", dependency=dependency)
    if group == "primary" and stage == "initial":
        submit(root, output, "secondary", "initial", "prepare")


def collect_stage(root, output, group, stage, model_context):
    source, _, _, prior, model, base, grid = model_context
    place = output / group / stage
    prepared = read(place / "prepared.tsv")
    result_file = place / "anchor_results.tsv"
    if not result_file.is_file():
        template = read(prior / "tested_values.tsv")[0]
        results = []
        for row in prepared:
            folder = place / "work" / row["anchor"]
            result, _, _ = collect_pairs(folder, row, template)
            if row["status"] == "Ready":
                result, _ = frozen_recovery(source, folder / "anchors" / row["anchor"], result,
                                           place / "recovery" / row["anchor"])
            results.append(result)
        write(result_file, results)
    results = read(result_file)
    trigger, verdict, reserve = RESERVE[group]
    if stage == "initial" and any(r["anchor"] == trigger and r["decision"] == verdict for r in results):
        current = sides(model, base, grid, group_results(output, read(prior / "tested_values.tsv"), group))
        row = next(r for r in current if side_key(r) == reserve[1:3])
        if row["status"] == "Unresolved":
            submit(root, output, group, "reserve", "prepare")
            return
    write(output / group / "complete.tsv", [dict(status="Complete", final_stage=stage)])
    publish(output, prior, model, base, grid)


def publish(output, prior, model, base, grid):
    with (output / ".publish.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (output / "run_receipt.tsv").exists():
            return
        if not all((output / group / "complete.tsv").exists() for group in ("primary", "secondary")):
            return
        audit_seeds(output, prior)
        points = read(prior / "tested_values.tsv")
        for group in ("primary", "secondary"):
            points = group_results(output, points, group)
        endpoints = sides(model, base, grid, points)
        previous = {side_key(row): row for row in read(prior / "direction_evidence.tsv")}
        results = [row for path in sorted(output.glob("*/*/anchor_results.tsv")) for row in read(path)]
        anchor_sides = {r["anchor"]: side_key(r) for path in output.glob("*/*/prepared.tsv") for r in read(path)}
        write(output / "anchor_results.tsv", results)
        evidence = []
        for row in endpoints:
            key = side_key(row)
            old = previous[key]
            reviewed = [r for r in results if anchor_sides[r["anchor"]] == key]
            if key == DEFERRED:
                reason = "Deferred as approved; prior lower domain-edge evidence retained"
            elif row["status"] != "Unresolved":
                reason = row["reason"]
            elif reviewed:
                reason = "Approved follow-up tests exhausted; " + "; ".join(f'{r["fixed_value"]}: {r["decision"]}' for r in reviewed)
            else:
                raise ValueError(f"An unresolved direction has no disposition: {key}")
            evidence.append(dict(row, previous_status=old["status"], previous_retained=old["retained"],
                                 previous_excluded=old["excluded"], previous_width=old["width"],
                                 followup_anchors=" ".join(r["anchor"] for r in reviewed),
                                 range_disposition="Deferred" if key == DEFERRED else row["status"],
                                 range_stop_reason=reason))
        write(output / "tested_values.tsv", points)
        write(output / "endpoint_status.tsv", endpoints)
        write(output / "direction_evidence.tsv", evidence)
        ranges_table(output, evidence)
        jobs = [read(path)[0] for path in output.glob("*/*/pair_job.tsv")]
        scheduled = sum(int(row["tasks"]) for row in jobs)
        if scheduled > MAX_PAIRS:
            raise ValueError("Slurm submissions exceed the approved number of new pairs")
        write(output / "run_receipt.tsv", [dict(status="Complete", parameters=14, directions=28,
              unresolved_directions=sum(row["status"] == "Unresolved" for row in endpoints),
              scheduled_pairs=scheduled, verified_pairs=sum(int(r["verified"]) for r in results),
              processed_pairs=sum(int(r["processed"]) for r in results),
              pair_and_recovery_core_hours=sum(float(r["core_hours"]) for r in results),
              anchor_count=len(results), deferred="p_mis_base Lower",
              condition="V7 four readouts with 16 fixed flow samples and strict donor inheritance")])


def worker(root, output, group, stage):
    place = output / group / stage
    manifest = read(place / "array_task_manifest.tsv")
    i = int(os.environ["SLURM_ARRAY_TASK_ID"])
    if not 1 <= i <= len(manifest) or int(manifest[i - 1]["task_id"]) != i:
        raise ValueError("The Slurm array index does not match the frozen manifest")
    entry = manifest[i - 1]
    run_pair(stage_paths(root)[0], place / "work" / entry["anchor"], int(entry["replicate"]),
             stop_at_failures=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("group", choices=("primary", "secondary"))
    parser.add_argument("stage", choices=("initial", "reserve"))
    parser.add_argument("action", choices=("prepare", "pair", "collect"))
    args = parser.parse_args()
    for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[variable] = "1"
    root, output, group, stage = args.root, args.output, args.group, args.stage
    if args.action == "pair":
        worker(root, output, group, stage)
        return
    (output / group).mkdir(parents=True, exist_ok=True)
    (output / "logs").mkdir(exist_ok=True)
    with (output / group / ".controller.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        action = prepare_stage if args.action == "prepare" else collect_stage
        action(root, output, group, stage, context(root))


if __name__ == "__main__":
    main()

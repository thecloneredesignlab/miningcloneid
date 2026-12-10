"""Run the approved V7 range search as dependent RED single-pair arrays."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import fcntl
import os
import shlex
from shutil import copyfile, copytree
import subprocess
import sys

from records import digest, read, write
from support_alpha_recovery import verify_hashes
from support_bootstrap import TOTAL, exact_score, load_vector, open_culture, outcomes, prepare_anchor, seed_manifest, summarize_draws
from support_endpoints import native
from support_o2_crit_array import collect_pairs, run_pair
from support_p_misseg_frozen_recovery import verify_archive
from support_priority_recovery import failed_arms, process_anchor, still_possible
from support_priority_recovery_stage2 import side_key, sides
from support_priority_recovery_stage3 import replay_sides
from support_range_search import MU_ANCHOR, plan_side


SEED_PREFIX = "20261204-v7-full-range-v1"
SLURM = Path("/cm/shared/apps/slurm/current/bin")
INITIAL_RECOVERY = ("buffer_n_exp_lower_parallel_anchor", "buffer_smax_lower_parallel_anchor")


def stage_paths(root):
    results = root / "results/synthetic_identifiability"
    return (
        results / "20261125_joint_flow_conditional_01",
        results / "20261125_joint_flow_support_v7_01",
        results / "20261202_v7_profile_priority_recovery_stage3_01",
        results / "20261203_v7_parallel_endpoint_round_01",
    )


def anchor_catalog(archive, output):
    results = archive.parent
    patterns = (
        "20261125_joint_flow_support_v7_01/anchors/*",
        "20261202_v7_profile_priority_recovery_stage3_01/anchors/*",
        "20261202_v7_buffer_beta_upper_midpoints_01/midpoint_*/anchors/*",
        "20261203_v7_p_misseg_lower_independent399_01/anchors/*",
        "20261203_v7_o2_crit_lower_single_anchor_01/anchors/*",
        "20261203_v7_o2_crit_lower_gap_01/anchors/*",
        "20261203_v7_o2_crit_lower_array_01/anchors/*",
        "20261203_v7_parallel_endpoint_round_01/new/*/anchors/*",
    )
    entries = {path.name: path for pattern in patterns for path in results.glob(pattern) if (path / "design.tsv").exists()}
    entries.update({path.name: path for path in sorted(output.glob("rounds/*/work/*/anchors/*"))
                    if (path / "design.tsv").exists()})
    return entries


def frozen_recovery(source, original, point, dest):
    total = int(point["processed"]) + int(point["unrun"])
    if point["decision"] != "Inconclusive" or int(point["unrun"]) or not int(point["unresolved"]):
        return point, 0.0
    draws = outcomes(original)
    if len(draws) != total:
        return point, 0.0
    design, = read(original / "design.tsv")
    eligible = {int(r["replicate"]): r for r in draws if r["status"] == "unresolved"}
    if (len(eligible) != int(point["unresolved"]) or any(r["nested"] != "True" or not failed_arms(r) for r in eligible.values())
            or not still_possible(original.name, design, {int(r["replicate"]): r for r in draws}, set(eligible), total=total)):
        return point, 0.0
    order = sorted(eligible, key=lambda i: abs(float(eligible[i]["signed"]) - float(design["observed_rise"])))
    result, pairs = process_anchor(source, original, dest, point, total=total, recovery_order=order)
    write(dest / "calibration.tsv", [result])
    write(dest / "pair_recovery.tsv", pairs)
    print(f"Frozen recovery {original.name}: {result['decision']}", flush=True)
    return result, sum(float(r["replay_cpu_seconds"]) for r in pairs) / 3600


def replay_and_seed(source, model, original, destination, total, namespace):
    design, = read(original / "design.tsv")
    coord = float(design["coordinate"])
    center = load_vector(model, original / "generator.tsv")
    base = load_vector(model, source / "F16_w1/baseline/best.tsv")
    baseline, _, _ = exact_score(model, base)
    restricted, error, _ = exact_score(model, center)
    if (digest(original / "generator.tsv") != design["generator_hash"]
            or abs(float(design["observed_baseline"]) - baseline) > 1e-6
            or abs(float(design["observed_restricted"]) - restricted) > 1e-6
            or abs(center[model.par.indices[design["parameter"]]] - coord) > 1e-12
            or min(model.supply(center)[0]) < 0):
        raise ValueError(f"The independent generating fit failed replay: {original.name}")
    destination.mkdir(parents=True, exist_ok=True)
    for name in ("generator.tsv", "solver_scaling.tsv"):
        copyfile(original / name, destination / name)
    write(destination / "seeds.tsv", seed_manifest(design["parameter"], coord, total=total, namespace=namespace))
    write(destination / "design.tsv", [dict(design, score_error=error, seed_hash=digest(destination / "seeds.tsv"))])


def resume_mu(archive, original, destination):
    destination.mkdir(parents=True, exist_ok=True)
    for name in ("design.tsv", "generator.tsv", "solver_scaling.tsv", "seeds.tsv"):
        copyfile(original / name, destination / name)
    copytree(original / "draws", destination / "draws")
    overlay = archive.parent / "20261202_v7_profile_priority_recovery_stage2_01/anchors" / MU_ANCHOR / "008/recovery.tsv"
    recovered, = read(overlay)
    paired, = read(destination / "draws/008/pair.tsv")
    if recovered["status"] != "verified" or recovered["dataset_hash"] != paired["dataset_hash"]:
        raise ValueError("The approved first-wave recovery does not match the frozen sample")
    write(destination / "draws/008/pair.tsv", [recovered])
    prior = outcomes(destination)
    if len(prior) != 25 or sum(r["status"] == "verified" for r in prior) != 23:
        raise ValueError("The frozen mu_hp 25-pair ledger did not replay")
    return prior


def prepare_probe(source, archive, folder, entry):
    name = entry["anchor"]
    total = int(entry["denominator"])
    original = Path(entry["prior_path"]) if entry["prior_path"] else None
    anchor = folder / "anchors" / name
    model = open_culture(source)
    namespace = f"{SEED_PREFIX}-{name}-{total}"
    prior = []
    if name == MU_ANCHOR:
        prior = resume_mu(archive, original, anchor)
        ready = True
    elif original is not None:
        replay_and_seed(source, model, original, anchor, total, namespace)
        ready = True
    else:
        ready = prepare_anchor(model, source, anchor, entry["parameter"], entry["fixed_value"], entry["coordinate"],
                               total=total, seed_namespace=namespace)
    checksum = ""
    if ready:
        design, = read(anchor / "design.tsv")
        seeds = read(anchor / "seeds.tsv")
        checksum = digest(anchor / "seeds.tsv")
        if (checksum != design["seed_hash"] or len({r["entropy"] for r in seeds}) != total
                or [int(r["replicate"]) for r in seeds] != list(range(1, total + 1))):
            raise ValueError(f"Seed manifest failed: {name}")
    if prior:
        write(folder / "admission.tsv", [dict(replicate=row["replicate"], job_id="frozen_archive",
                    failures_before_admission=0, state=row["status"]) for row in prior])
    prepared = dict(entry, status="Ready" if ready else "Observed fit unresolved", seeds=total if ready else 0,
                    seed_sha256=checksum, reused_pairs=len(prior), reused_core_hours=sum(float(r["cpu_seconds"]) for r in prior)/3600)
    write(folder / "preparation.tsv", [prepared])
    return prepared


def ranges_table(output, endpoints):
    parameters = dict.fromkeys(row["parameter"] for row in endpoints)
    index = {side_key(row): row for row in endpoints}
    fields = ("domain", "retained", "excluded", "width", "status", "reason", "later_retained", "supply_excluded")
    rows = [dict(parameter=param, estimate=index[(param, "Lower")]["estimate"],
                 **{f"{side.lower()}_{field}": index[(param, side)][field] for side in ("Lower", "Upper") for field in fields})
            for param in parameters]
    if len(rows) != 14 or len(index) != 28:
        raise ValueError("The range report must cover all 14 mechanisms and 28 sides")
    write(output / "range_table.tsv", rows)


def apply_results(points, rows, results):
    replacements = {row["prior_anchor"]: result for row, result in zip(rows, results) if row["prior_anchor"]}
    if not replacements.keys() <= {p["anchor"] for p in points}:
        raise ValueError("An independent run has no corresponding prior anchor")
    return [*(replacements.get(p["anchor"], p) for p in points),
            *(result for row, result in zip(rows, results) if not row["prior_anchor"])]


def scheduler_submit(root, output, round_number, phase, *, tasks=0, dependency=""):
    logs = output / "logs"
    logs.mkdir(exist_ok=True)
    tag = f"range_r{round_number:03d}_{phase}"
    command = [sys.executable, "-B", str(Path(__file__).resolve()), phase, str(root), str(output), str(round_number)]
    cpus = 1 if phase == "pair" else 8
    args = [str(SLURM / "sbatch"), "--parsable", "--account=tao.li2", "--partition=red", "--qos=xxlarge",
            "--time=12:00:00", "--ntasks=1", f"--cpus-per-task={cpus}", "--mem=2G" if tasks else "--mem=12G",
            f"--job-name=v7-{tag}", f"--chdir={root}"]
    pattern = "%A_%a" if tasks else "%j"
    args += [f"--output={logs / (tag+'-'+pattern+'.out')}", f"--error={logs / (tag+'-'+pattern+'.err')}"]
    if tasks:
        args += [f"--array=1-{tasks}"]
    if dependency:
        args += [f"--dependency={dependency}"]
    args += ["--wrap=" + shlex.join(command)]
    response = subprocess.run(args, text=True, capture_output=True, check=True).stdout.strip()
    return response.split(";", 1)[0]


def controller(root, output, number):
    with (output / ".range.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        controller_locked(root, output, number)


def controller_locked(root, output, number):
    source, archive, stage3, previous = stage_paths(root)
    code = Path(__file__).resolve().parent
    model = open_culture(source)
    base = load_vector(model, source / "F16_w1/baseline/best.tsv")
    grid = read(source / "F16_w1/profile_summary.tsv")
    target = output / "rounds" / f"round_{number:03d}"
    if (target / "submission.tsv").exists():
        raise ValueError("The current round already has a submission ledger")
    cpu, new_pairs = 0.0, 0
    catalog = anchor_catalog(archive, output)
    if number == 1:
        verify_hashes(source, stage3, code / "stage3_manifest.sha256")
        verify_archive(previous, code / "previous_manifest.sha256")
        points = read(previous / "tested_values.tsv")
        replay_sides(previous, sides(model, base, grid, points))
        for i, point in enumerate(points):
            if point["anchor"] in INITIAL_RECOVERY:
                points[i], hours = frozen_recovery(source, catalog[point["anchor"]], point, target / "recovery" / point["anchor"])
                cpu += hours
    else:
        last = output / "rounds" / f"round_{number - 1:03d}"
        points = read(last / "prior_tested_values.tsv")
        prepared = read(last / "prepared.tsv")
        results = []
        for entry in prepared:
            folder = last / "work" / entry["anchor"]
            result, _, _ = collect_pairs(folder, entry, points[0])
            new_pairs += int(result["processed"]) - int(entry["reused_pairs"])
            cpu += float(result["core_hours"]) - float(entry["reused_core_hours"])
            if entry["status"] == "Ready":
                result, hours = frozen_recovery(source, folder / "anchors" / entry["anchor"], result,
                                                last / "recovery" / entry["anchor"])
                cpu += hours
            results.append(result)
        write(last / "anchor_results.tsv", results)
        write(last / "round_accounting.tsv", [dict(array_pairs=new_pairs, core_hours=cpu)])
        points = apply_results(points, prepared, results)

    endpoints = sides(model, base, grid, points)
    write(output / "tested_values.tsv", points)
    write(output / "endpoint_status.tsv", endpoints)
    planned, adjudication = [], []
    for row in endpoints:
        proposal, reason = plan_side(row, points)
        adjudication.append(dict(row, range_disposition=("Search continues" if proposal else row["status"]),
                                 range_stop_reason=reason))
        if proposal:
            coordinate, total, prior, method = proposal
            name, side = side_key(row)
            anchor = MU_ANCHOR if method == "Continue frozen 25-of-199 batch" else f"range_r{number:03d}_{name}_{side.lower()}"
            planned.append(dict(anchor=anchor, parameter=name, side=side, coordinate=coordinate,
                                fixed_value=native(model, base, name, coordinate), denominator=total,
                                prior_anchor=prior, prior_path=str(catalog[prior]) if prior else "", method=method))
    write(output / "direction_evidence.tsv", adjudication)
    ranges_table(output, adjudication)
    unresolved = sum(row["status"] == "Unresolved" for row in endpoints)
    write(output / "progress.tsv", [dict(round=number, queued_anchors=len(planned), unresolved_directions=unresolved)])
    if not planned:
        totals = [read(path)[0] for path in output.glob("rounds/*/round_accounting.tsv")]
        write(output / "run_receipt.tsv", [dict(
            status="Complete", ranges=14, directions_reviewed=28, unresolved_directions=unresolved,
            finished_rounds=number - 1, additional_pairs=sum(int(row["array_pairs"]) for row in totals),
            pair_and_recovery_core_hours=sum(float(row["core_hours"]) for row in totals),
            condition="V7 four readouts with 16 fixed flow samples and strict donor inheritance",
        )])
        print(f"Full range review complete. {unresolved} sides remain unresolved by the registered evidence.", flush=True)
        return
    write(target / "prior_tested_values.tsv", points)
    write(target / "plan.tsv", planned)
    with ProcessPoolExecutor(max_workers=8) as pool:
        jobs = [pool.submit(prepare_probe, source, archive, target / "work" / entry["anchor"], entry) for entry in planned]
        prepared = [job.result() for job in jobs]
    write(target / "prepared.tsv", prepared)
    tasks = [(p["anchor"], i) for p in prepared if p["status"] == "Ready"
             for i in range(int(p["reused_pairs"]) + 1, int(p["denominator"]) + 1)]
    parent = os.environ["SLURM_JOB_ID"]
    submission = []
    dependency = "afterok:" + parent
    if tasks:
        write(target / "array_task_manifest.tsv", [dict(task_id=n, anchor=name, replicate=i)
                                                   for n, (name, i) in enumerate(tasks, 1)])
        array = scheduler_submit(root, output, number, "pair", tasks=len(tasks), dependency=dependency)
        submission.append(dict(phase="pair_array", job_id=array, tasks=len(tasks)))
        write(target / "submission.tsv", submission)
        dependency = "afterany:" + array
    next_job = scheduler_submit(root, output, number + 1, "controller", dependency=dependency)
    submission.append(dict(phase="next_controller", job_id=next_job, tasks=1))
    write(target / "submission.tsv", submission)
    print(f"Round {number}: {len(planned)} anchors and {len(tasks)} new pairs. Next controller {next_job}.", flush=True)


def pair(root, output, number):
    target = output / "rounds" / f"round_{number:03d}"
    manifest = read(target / "array_task_manifest.tsv")
    index = int(os.environ["SLURM_ARRAY_TASK_ID"])
    if not 1 <= index <= len(manifest) or int(manifest[index - 1]["task_id"]) != index:
        raise ValueError("The task ID is outside the sealed pair manifest")
    entry = manifest[index - 1]
    run_pair(stage_paths(root)[0], target / "work" / entry["anchor"], int(entry["replicate"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("controller", "pair"))
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("round", type=int)
    args = parser.parse_args()
    if args.phase == "controller":
        args.output.mkdir(parents=True, exist_ok=True)
        controller(args.root, args.output, args.round)
    else:
        pair(args.root, args.output, args.round)

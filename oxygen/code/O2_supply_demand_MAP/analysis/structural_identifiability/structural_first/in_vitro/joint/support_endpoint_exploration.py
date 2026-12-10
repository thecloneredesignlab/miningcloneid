"""Run the registered second V7 follow-up on seven unresolved endpoint directions."""

import argparse
import fcntl
import math
import os
from pathlib import Path

import numpy as np

from records import digest, read, write
from fit import saved
from support_alpha_recovery import verify_hashes
from support_bootstrap import exact_score, load_vector, mapping, outcomes, prepare_anchor, qualified
from support_endpoint_followup import audit_seeds, context, submit, worker
from support_endpoints import TOL, native
from support_full_range import anchor_catalog, apply_results, frozen_recovery, ranges_table, replay_and_seed
from support_o2_crit_array import collect_pairs
from support_p_misseg_frozen_recovery import verify_archive
from support_priority_recovery import failed_arms, recover_pair
from support_priority_recovery_stage2 import side_key, sides
from support_priority_recovery_stage3 import replay_sides


PREVIOUS = "20261204_v7_endpoint_followup_01"
OLDER = "20261204_v7_full_range_01"
PRIMARY = (
    ("n_o_lower_232", "n_O", "Lower", 2.32, 3199),
    ("n_o_upper_3795", "n_O", "Upper", 3.795, 3199),
    ("buffer_smax_upper_0855", "buffer_smax", "Upper", 0.855, 1599),
    ("buffer_smax_upper_0874", "buffer_smax", "Upper", 0.874, 1599),
)
SECONDARY = (
    ("k_o_mis_upper_25e6", "k_o_mis", "Upper", 2.5e-5, 1599),
    ("mu_hp_upper_010178", "mu_hp", "Upper", 0.010178336825990607, 1599),
    ("gamma_growth_lower_154", "gamma_growth", "Lower", 1.54, 1599),
    ("p_mis_base_lower_7533e7", "p_mis_base", "Lower", 0.0007533150951473333, 1599),
)
GROUPS = ("priority", "remaining", "k_reserve", "gamma_edge")
MAX_PAIRS = 23990
SEED_NAMESPACE = "20261204-v7-endpoint-exploration-v1"
K_RESERVE = 1599
GAMMA_RESERVE = 6399
MAX_GAMMA_FAILURES = 4
GAMMA_ARCHIVE = "gamma_growth_lower_edge"


def schedule(root, output, group, stage, action, **kwargs):
    return submit(root, output, group, stage, action, entrypoint=__file__, job_prefix="v7-ex", **kwargs)


def check_seeds(output, prior):
    audit_seeds(output, prior, older=(prior.parent / OLDER,), max_pairs=MAX_PAIRS)


def preflight(output, source, stage3, prior, model, base, grid):
    code = Path(__file__).resolve().parent
    verify_hashes(source, stage3, code / "stage3_manifest.sha256")
    verify_archive(prior, code / "exploration_prior.sha256")
    endpoints = sides(model, base, grid, read(prior / "tested_values.tsv"))
    replay_sides(prior, endpoints)
    expected = {item[1:3] for item in (*PRIMARY, *SECONDARY)}
    if {side_key(row) for row in endpoints if row["status"] == "Unresolved"} != expected or len(expected) != 7:
        raise ValueError("The frozen V7 inventory differs from the seven approved directions")
    main_pairs = sum(item[4] for item in (*PRIMARY, *SECONDARY))
    if main_pairs != 15992 or main_pairs + K_RESERVE + GAMMA_RESERVE != MAX_PAIRS:
        raise ValueError("The campaign differs from the approved pair budget")
    (baseline_row,) = read(source / "F16_w1/baseline/best.tsv")
    loss, error, _ = exact_score(model, base)
    _, agrees = qualified(model, read(source / "F16_w1/baseline/attempts.tsv"))
    margin = float(min(model.supply(base)[0]))
    if not agrees or margin < 0 or abs(loss - float(baseline_row["loss"])) > 1e-6:
        raise ValueError("The unrestricted fit did not reproduce")
    write(output / "baseline_replay.tsv", [dict(status="Verified", baseline=loss, independent_error=error,
          minimum_supply=margin, independent_starts_agree=agrees, prior_directions=28)])


def all_points(output, prior):
    points = read(prior / "tested_values.tsv")
    for group in GROUPS:
        path = output / group / "calibration"
        if (path / "anchor_results.tsv").exists():
            points = apply_results(points, read(path / "prepared.tsv"), read(path / "anchor_results.tsv"))
    return points


def candidate_generators(archive, prior, output):
    catalog = anchor_catalog(archive, prior.parent / OLDER)
    for run in (prior, output):
        catalog.update({p.parent.name: p.parent for p in run.glob("*/*/work/*/anchors/*/generator.tsv")})
    return catalog


def gamma_archive(prior):
    parent = prior / "secondary/initial"
    return parent / "work" / GAMMA_ARCHIVE / "anchors" / GAMMA_ARCHIVE, parent / "recovery" / GAMMA_ARCHIVE


def prepare_one(place, spec, model_context, points, direction, catalog):
    source, _, _, prior, model, base, _ = model_context
    name, parameter, side, value, total = spec
    j = model.par.indices[parameter]
    natural = model.par.unpack(base)[0][model.par.slots]
    natural[j] = value
    coordinate = float(model.par.normal(natural)[j])
    if not math.isclose(native(model, base, parameter, coordinate), value, rel_tol=1e-12):
        raise ValueError(f"The fixed value cannot be represented: {name}")
    if direction["status"] != "Unresolved":
        raise ValueError(f"The direction is already resolved: {name}")
    if direction["excluded_coordinate"] != "":
        lo, hi = sorted(float(direction[k]) for k in ("retained_coordinate", "excluded_coordinate"))
    else:
        lo, hi = sorted((float(direction["retained_coordinate"]), 0.0 if side == "Lower" else 1.0))
    hits = [p for p in points if p["parameter"] == parameter and abs(float(p["coordinate"]) - coordinate) <= TOL]
    previous = ""
    bank = None
    if name == "mu_hp_upper_010178":
        previous = "range_r006_mu_hp_upper"
        bank = prior / "secondary/initial/work/mu_hp_upper_new/mu_observed_attempts.tsv"
    elif name == "gamma_growth_lower_150":
        previous = GAMMA_ARCHIVE
        bank = source / "F16_w1/gamma_growth/point_00.tsv"
    elif name == "p_mis_base_lower_7533e7":
        bank = source / "F16_w1/p_mis_base/point_07.tsv"
    if previous:
        if len(hits) != 1 or hits[0]["anchor"] != previous or hits[0]["decision"] in {"Retained", "Excluded"}:
            raise ValueError(f"The archived point is not the approved unresolved anchor: {name}")
        coordinate = float(hits[0]["coordinate"])
    elif hits or not lo < coordinate < hi:
        raise ValueError(f"The new point already exists or lies outside the active span: {name}")
    folder = place / "work" / name
    anchor = folder / "anchors" / name
    namespace = f"{SEED_NAMESPACE}-{name}-{total}"
    if name == "gamma_growth_lower_150":
        original, _ = gamma_archive(prior)
        validated, agrees = qualified(model, read(bank))
        if not agrees or max(abs(saved(model, validated) - load_vector(model, original / "generator.tsv"))) > 1e-10:
            raise ValueError("The archived lower-domain generator differs from its qualified witness")
        replay_and_seed(source, model, original, anchor, total, namespace)
        ready = True
    else:
        candidates = [p for p in points if p["parameter"] == parameter and p["anchor"] in catalog
                      and p["decision"] in {"Retained", "Excluded"}]
        nearest = [min(flank, key=lambda p: abs(float(p["coordinate"]) - coordinate))
                   for flank in ([p for p in candidates if float(p["coordinate"]) < coordinate],
                                 [p for p in candidates if float(p["coordinate"]) > coordinate]) if flank]
        starts = [load_vector(model, catalog[p["anchor"]] / "generator.tsv") for p in nearest]
        ready = prepare_anchor(model, source, anchor, parameter, value, coordinate, total=total,
                               seed_namespace=namespace, continuation_starts=starts, observed_bank=bank)
    checksum = digest(anchor / "seeds.tsv") if ready else ""
    if ready and len(read(anchor / "seeds.tsv")) != total:
        raise ValueError(f"The seed list differs from the approved denominator: {name}")
    result = dict(anchor=name, parameter=parameter, side=side, fixed_value=value, coordinate=coordinate,
                  denominator=total, prior_anchor=previous, status="Ready" if ready else "Observed fit unresolved",
                  seeds=total if ready else 0, seed_sha256=checksum)
    write(folder / "preparation.tsv", [result])
    return result


def prepare_calibration(root, output, group, model_context):
    source, archive, stage3, prior, model, base, grid = model_context
    if group == "priority":
        preflight(output, source, stage3, prior, model, base, grid)
    if not (output / "baseline_replay.tsv").is_file():
        raise ValueError("The baseline has no verified replay")
    points = all_points(output, prior)
    index = {side_key(row): row for row in sides(model, base, grid, points)}
    if group == "k_reserve":
        initial = read(output / "remaining/calibration/anchor_results.tsv")
        k = next(r for r in initial if r["anchor"] == "k_o_mis_upper_25e6")
        upper = index[("k_o_mis", "Upper")]
        if k["decision"] != "Excluded" or not 0.02 < float(upper["width"]) <= 0.04:
            raise ValueError("The k_o_mis reserve trigger is absent")
        midpoint = (float(upper["retained_coordinate"]) + float(upper["excluded_coordinate"])) / 2
        specs = (("k_o_mis_upper_midpoint", "k_o_mis", "Upper", native(model, base, "k_o_mis", midpoint), K_RESERVE),)
    elif group == "gamma_edge":
        audit, = read(output / group / "diagnostic/quality_receipt.tsv")
        if audit["gate"] != "Passed":
            raise ValueError("The frozen-sample gamma_growth quality gate did not pass")
        specs = (("gamma_growth_lower_150", "gamma_growth", "Lower", 1.5, GAMMA_RESERVE),)
    else:
        specs = PRIMARY if group == "priority" else SECONDARY
    catalog = candidate_generators(archive, prior, output)
    place = output / group / "calibration"
    receipt = place / "prepared.tsv"
    if not receipt.exists():
        prepared = []
        for spec in specs:
            recorded = place / "work" / spec[0] / "preparation.tsv"
            row = read(recorded)[0] if recorded.exists() else prepare_one(
                place, spec, model_context, points, index[spec[1:3]], catalog)
            prepared.append(row)
        write(receipt, prepared)
    prepared = read(receipt)
    check_seeds(output, prior)
    tasks = [(r["anchor"], rep) for r in prepared if r["status"] == "Ready"
             for rep in range(1, int(r["denominator"]) + 1)]
    dependency = ""
    if tasks:
        write(place / "array_task_manifest.tsv", [dict(task_id=i, anchor=name, replicate=rep)
              for i, (name, rep) in enumerate(tasks, 1)])
        dependency = "afterany:" + schedule(root, output, group, "calibration", "pair", tasks=len(tasks))
    schedule(root, output, group, "calibration", "collect", dependency=dependency)
    if group == "priority":
        schedule(root, output, "remaining", "calibration", "prepare")


def write_complete(output, group, reason):
    write(output / group / "complete.tsv", [dict(status="Complete", reason=reason)])


def collect_calibration(root, output, group, model_context):
    source, _, _, prior, model, base, grid = model_context
    place = output / group / "calibration"
    result_file = place / "anchor_results.tsv"
    if not result_file.exists():
        template = read(prior / "tested_values.tsv")[0]
        results = []
        for row in read(place / "prepared.tsv"):
            folder = place / "work" / row["anchor"]
            result, _, _ = collect_pairs(folder, row, template)
            if row["status"] == "Ready":
                result, _ = frozen_recovery(source, folder / "anchors" / row["anchor"], result,
                                           place / "recovery" / row["anchor"])
            results.append(result)
        write(result_file, results)
    if group == "remaining":
        results = {r["anchor"]: r for r in read(result_file)}
        if results["k_o_mis_upper_25e6"]["decision"] == "Excluded":
            current = {side_key(r): r for r in sides(model, base, grid, all_points(output, prior))}
            width = float(current[("k_o_mis", "Upper")]["width"])
            if 0.02 < width <= 0.04:
                schedule(root, output, "k_reserve", "calibration", "prepare")
            else:
                write_complete(output, "k_reserve", "A midpoint could not further close the bracket")
        else:
            write_complete(output, "k_reserve", "The primary k_o_mis anchor was not excluded")
        if results["gamma_growth_lower_154"]["decision"] == "Retained":
            schedule(root, output, "gamma_edge", "diagnostic", "prepare")
        else:
            write_complete(output, "gamma_edge", "The primary gamma_growth anchor was not retained")
    write_complete(output, group, "All registered calibration tests collected")
    publish(output, prior, model, base, grid)


def prepare_gamma_diagnostic(root, output, prior):
    original, recovery = gamma_archive(prior)
    summary, = read(recovery / "calibration.tsv")
    previous = read(recovery / "pair_recovery.tsv")
    remaining = {int(r["replicate"]): r for r in previous if r["final_status"] == "unresolved"}
    if (len(remaining), int(summary["verified"]), int(summary["processed"]), int(summary["unrun"])) != (32, 1567, 1599, 0):
        raise ValueError("The frozen audit must use the 32 unresolved pairs from the verified 1,599-pair batch")
    ledger = {int(r["replicate"]): r for r in outcomes(original)}
    manifest = []
    for rep, prior_result in sorted(remaining.items()):
        row = ledger[rep]
        folder = original / "draws" / f"{rep:03d}"
        arms = ",".join(failed_arms(row))
        if (prior_result["dataset_sha256"] != row["dataset_hash"] or digest(folder / "observations.tsv") != row["dataset_hash"]
                or row["status"] != "unresolved" or row["nested"] != "True" or not arms
                or prior_result["eligible_arms"] != arms or int(prior_result["new_starts"]) != 0):
            raise ValueError(f"The frozen gamma_growth pair no longer matches the approved failed arms: {rep}")
        manifest.append(dict(task_id=len(manifest) + 1, replicate=rep, dataset_hash=row["dataset_hash"],
                             pair_hash=digest(folder / "pair.tsv"), failed_arms=arms))
    place = output / "gamma_edge/diagnostic"
    write(place / "frozen_manifest.tsv", manifest)
    job = schedule(root, output, "gamma_edge", "diagnostic", "pair", tasks=len(manifest))
    schedule(root, output, "gamma_edge", "diagnostic", "collect", dependency="afterany:" + job)


def gamma_diagnostic_worker(root, output):
    source, _, _, prior, model, base, _ = context(root, PREVIOUS)
    place = output / "gamma_edge/diagnostic"
    manifest = read(place / "frozen_manifest.tsv")
    i = int(os.environ["SLURM_ARRAY_TASK_ID"])
    if not 1 <= i <= len(manifest) or int(manifest[i - 1]["task_id"]) != i:
        raise ValueError("The array index is outside the gamma_growth diagnostic manifest")
    row = manifest[i - 1]
    original, _ = gamma_archive(prior)
    rep = int(row["replicate"])
    folder = original / "draws" / f"{rep:03d}"
    pair, = read(folder / "pair.tsv")
    if (digest(folder / "pair.tsv") != row["pair_hash"] or pair["dataset_hash"] != row["dataset_hash"]
            or ",".join(failed_arms(pair)) != row["failed_arms"]):
        raise ValueError("The frozen diagnostic pair failed its checksum or arm check")
    design, = read(original / "design.tsv")
    x = load_vector(model, original / "generator.tsv")
    fixed = mapping(model, "gamma_growth", float(design["coordinate"]), x)
    scaling = np.array([float(r["scale"]) for r in read(original / "solver_scaling.tsv")])
    dest = place / "pairs" / f"{rep:03d}"
    receipt = dest / "recovery.tsv"
    if not receipt.exists():
        result = recover_pair(model, folder, dest, pair, fixed, x, base, scaling)
        write(receipt, [result])


def collect_gamma_diagnostic(root, output, model_context):
    _, _, _, prior, model, base, grid = model_context
    place = output / "gamma_edge/diagnostic"
    rows = []
    for entry in read(place / "frozen_manifest.tsv"):
        receipt = place / "pairs" / f'{int(entry["replicate"]):03d}' / "recovery.tsv"
        row = read(receipt)[0] if receipt.exists() else {}
        if row and row["dataset_hash"] != entry["dataset_hash"]:
            raise ValueError("Recovered pair hash does not match the sealed diagnostic manifest")
        verified = row.get("status") == "verified" and row.get("nested") == "True"
        rows.append(dict(entry, status="Verified" if verified else "Unresolved",
                         new_starts=row.get("recovery_starts", 0), cpu_seconds=row.get("recovery_cpu_seconds", 0)))
    unresolved = sum(row["status"] != "Verified" for row in rows)
    passed = unresolved <= MAX_GAMMA_FAILURES
    write(place / "quality_results.tsv", rows)
    write(place / "quality_receipt.tsv", [dict(gate="Passed" if passed else "Not passed",
          original_pairs=1599, frozen_pairs_reviewed=len(rows), unresolved=unresolved,
          max_unresolved=MAX_GAMMA_FAILURES, new_pairs=0)])
    if passed:
        schedule(root, output, "gamma_edge", "calibration", "prepare")
    else:
        write_complete(output, "gamma_edge", "The frozen-sample numerical quality gate was not met")
        publish(output, prior, model, base, grid)


def publish(output, prior, model, base, grid):
    with (output / ".publish.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (output / "run_receipt.tsv").exists() or not all((output / g / "complete.tsv").exists() for g in GROUPS):
            return
        check_seeds(output, prior)
        points = all_points(output, prior)
        endpoints = sides(model, base, grid, points)
        previous = {side_key(row): row for row in read(prior / "direction_evidence.tsv")}
        results = [r for p in sorted(output.glob("*/calibration/anchor_results.tsv")) for r in read(p)]
        anchor_sides = {r["anchor"]: side_key(r) for p in output.glob("*/calibration/prepared.tsv") for r in read(p)}
        evidence = []
        for row in endpoints:
            key = side_key(row)
            old = previous[key]
            reviewed = [r for r in results if anchor_sides[r["anchor"]] == key]
            reason = row["reason"]
            if row["status"] == "Unresolved":
                if not reviewed:
                    raise ValueError(f"An unresolved direction was omitted: {key}")
                reason = "Approved tests exhausted. " + ". ".join(f'{r["fixed_value"]}: {r["decision"]}' for r in reviewed)
                if key == ("gamma_growth", "Lower"):
                    reason += ". " + read(output / "gamma_edge/complete.tsv")[0]["reason"]
            evidence.append(dict(row, previous_status=old["status"], previous_retained=old["retained"],
                                 previous_excluded=old["excluded"], previous_width=old["width"],
                                 followup_anchors=" ".join(r["anchor"] for r in reviewed),
                                 range_disposition=row["status"], range_stop_reason=reason))
        write(output / "anchor_results.tsv", results)
        write(output / "tested_values.tsv", points)
        write(output / "endpoint_status.tsv", endpoints)
        write(output / "direction_evidence.tsv", evidence)
        ranges_table(output, evidence)
        scheduled = sum(int(read(p)[0]["tasks"]) for p in output.glob("*/calibration/pair_job.tsv"))
        registered = sum(int(r["denominator"]) for p in output.glob("*/calibration/prepared.tsv")
                         for r in read(p) if r["status"] == "Ready")
        if scheduled != registered or scheduled > MAX_PAIRS:
            raise ValueError("Slurm submissions differ from the approved pair inventory")
        quality = output / "gamma_edge/diagnostic/quality_results.tsv"
        technical = read(quality) if quality.exists() else []
        write(output / "run_receipt.tsv", [dict(status="Complete", parameters=14, directions=28,
              unresolved_directions=sum(r["status"] == "Unresolved" for r in endpoints),
              scheduled_pairs=scheduled, verified_pairs=sum(int(r["verified"]) for r in results),
              processed_pairs=sum(int(r["processed"]) for r in results),
              pair_and_recovery_core_hours=sum(float(r["core_hours"]) for r in results),
              gamma_frozen_audit_pairs=len(technical),
              gamma_frozen_audit_core_hours=sum(float(r["cpu_seconds"]) for r in technical) / 3600,
              anchor_count=len(results),
              condition="V7 four readouts with 16 fixed flow samples and strict donor inheritance")])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("group", choices=GROUPS)
    parser.add_argument("stage", choices=("calibration", "diagnostic"))
    parser.add_argument("action", choices=("prepare", "pair", "collect"))
    args = parser.parse_args()
    root, output, group, stage, action = args.root, args.output, args.group, args.stage, args.action
    if stage == "diagnostic" and group != "gamma_edge":
        raise ValueError("Only the gamma_growth reserve has a frozen-pair diagnostic")
    if action == "pair":
        if stage == "diagnostic":
            gamma_diagnostic_worker(root, output)
        else:
            worker(root, output, group, stage)
        return
    (output / group).mkdir(parents=True, exist_ok=True)
    (output / "logs").mkdir(exist_ok=True)
    with (output / group / ".controller.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        info = context(root, PREVIOUS)
        if stage == "diagnostic":
            if action == "prepare":
                prepare_gamma_diagnostic(root, output, info[3])
            else:
                collect_gamma_diagnostic(root, output, info)
        elif action == "prepare":
            prepare_calibration(root, output, group, info)
        else:
            collect_calibration(root, output, group, info)


if __name__ == "__main__":
    main()

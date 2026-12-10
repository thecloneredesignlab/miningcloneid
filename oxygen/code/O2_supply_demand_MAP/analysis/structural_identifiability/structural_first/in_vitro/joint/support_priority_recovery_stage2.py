"""Apply the bounded second recovery stage to the V7 stage-one overlay."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import fcntl
from pathlib import Path

import numpy as np

from records import digest, read, write
from support_bootstrap import TOTAL, WAVE, load_vector, open_culture, outcomes, summarize_draws
from support_endpoints import direction
from support_priority_recovery import MAX_STARTS_PER_ARM, pair_record, preflight, process_anchor


COMPLETED = (
    ("b008_1_buffer_smax", 7, 7),
    ("b006_4_buffer_beta", 8, 8),
    ("b024_4_buffer_n_exp", 5, 5),
    ("b003_3_n_O", 4, 4),
    ("b021_3_n_O", 6, 7),
)
FIRST_WAVES = (
    ("b010_3_mu_hp", 3, 3),
    ("b017_4_n_O", 3, 3),
)
SUMMARY_KEYS = ("decision", "verified", "unresolved", "unrun", "exceedances", "p_lower", "p_upper",
                "mc_lower", "mc_upper")
SIDE_KEYS = ("status", "reason", "retained", "excluded", "width")


def side_key(row):
    return row["parameter"], row["side"]


def overlay(points, summaries):
    return [dict(p, **summaries.get(p["anchor"], {})) for p in points]


def sides(model, base, grid, points):
    return [direction(model, name, base, grid, points, lower)
            for name in model.par.names[:14] for lower in (True, False)]


def need_first_wave(summary, side_table):
    key = summary["parameter"], "Upper" if summary["parameter"] == "mu_hp" else "Lower"
    side = side_table[key]
    return side["status"] == "Unresolved" and side["excluded"] == ""


def deferred_wave(anchor, old):
    spec, = read(anchor / "design.tsv")
    ledger = outcomes(anchor)
    summary = summarize_draws(anchor.name, spec, ledger)
    if any(str(summary[k]) != old[k] for k in ("verified", "unresolved", "unrun", "exceedances", "decision")):
        raise ValueError("A deferred first-wave ledger does not match the previous overlay")
    records = [pair_record(anchor.name, spec["parameter"], int(p["replicate"]), p, p,
                           "Not needed after completed-anchor review")
               for p in ledger if p["status"] == "unresolved"]
    return summary, records


def wave_projection(archive, anchor_name, summary, records, required):
    number = int(anchor_name.split("_")[0][1:])
    gate = archive / "batches" / f"batch_{number:03d}" / "first_wave_gate.tsv"
    peer_rows = read(gate)
    original, = (r for r in peer_rows if r["anchor"] == anchor_name)
    pairs = outcomes(archive / "anchors" / anchor_name)
    if len(pairs) != WAVE or int(original["processed"]) != WAVE or int(original["verified"]) != 22:
        raise ValueError("First-wave recovery is limited to the sealed 22-of-25 cases")
    inspected = {int(r["replicate"]): r for r in records}
    costs = [float(p["cpu_seconds"]) + float(
        inspected.get(int(p["replicate"]), {}).get("replay_cpu_seconds", 0)
    ) for p in pairs]
    projected = (sum(costs) + 1.25 * np.quantile(costs, 0.75) * (TOTAL - len(costs))) / 3600
    batch_projected = projected + sum(float(r["projected_core_hours"])
                                      for r in peer_rows if r["anchor"] != anchor_name)
    quality = int(summary["verified"]) >= 23
    return dict(anchor=anchor_name, parameter=summary["parameter"], fixed_value=summary["fixed_value"],
                recovery_needed=required, original_verified=original["verified"], current_verified=summary["verified"],
                processed=summary["processed"], current_unrun=summary["unrun"],
                quality_gate_passed=quality, projected_anchor_core_hours=projected,
                projected_original_batch_core_hours=batch_projected,
                projected_budget_gate_passed=bool(batch_projected <= 28),
                current_decision=summary["decision"])


def write_evidence(output, previous_rows, before, after, tested, points, summaries, actions):
    old_sides = {side_key(r): r for r in before}
    new_sides = {side_key(r): r for r in after}
    evidence = []
    for record in previous_rows:
        key = side_key(record)
        old, new = old_sides[key], new_sides[key]
        sign = -1 if key[1] == "Lower" else 1
        relevant = [p for p in points if p["parameter"] == key[0]
                    and sign * (float(p["coordinate"]) - float(old["estimate_coordinate"])) > 1e-8]
        candidates = [p for p in relevant if p["anchor"] in summaries]
        reviewed = [p for p in candidates if actions[p["anchor"]] != "Not needed"]
        changed = [p for p in reviewed if p["decision"] != tested[p["anchor"]]["decision"]]
        row = dict(record)
        for field in SIDE_KEYS:
            key_name = "normalized_width" if field == "width" else field
            row[f"stage1_{key_name}"] = old[field]
            row[f"current_{key_name}"] = new[field]
        row.update(
            excluded_anchors=sum(p["decision"] == "Excluded" for p in relevant),
            retained_anchors=sum(p["decision"] == "Retained" for p in relevant),
            inconclusive_anchors=sum(p["decision"] == "Inconclusive" for p in relevant),
            stage2_eligible_anchors=",".join(p["anchor"] for p in candidates),
            stage2_reviewed_anchors=",".join(p["anchor"] for p in reviewed),
            stage2_changed_anchors=",".join(p["anchor"] for p in changed),
            stage2_review_actions=" | ".join(f'{p["anchor"]}: {actions[p["anchor"]]}' for p in candidates),
            stage2_current_decisions=" | ".join(f'{p["anchor"]}: {p["decision"]}' for p in candidates),
        )
        evidence.append(row)
    if (len(evidence) != 20 or len({side_key(r) for r in evidence}) != 20
            or any(r["original_status"] != "Unresolved" for r in evidence)):
        raise ValueError("The updated evidence must cover the 20 originally unresolved directions")
    write(output / "direction_evidence.tsv", evidence)


def run(source, archive, previous, output, workers):
    output.mkdir(parents=True, exist_ok=True)
    with (output / ".stage2.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        previous_receipt, = read(previous / "run_receipt.tsv")
        if previous_receipt["status"] != "Complete" or previous_receipt["directions_reviewed"] != "20":
            raise ValueError("Stage one must be complete before second-stage admission")
        original = read(previous / "tested_values.tsv")
        tested = {r["anchor"]: r for r in original}
        approved = COMPLETED + FIRST_WAVES
        wave_names = {name for name, _, _ in FIRST_WAVES}
        hashes = preflight(archive, output, tested, approved=approved, first_waves=wave_names)
        inputs = [previous / p for p in ("tested_values.tsv", "endpoint_status.tsv", "direction_evidence.tsv", "run_receipt.tsv")]
        inputs.extend(source / "F16_w1" / p for p in ("baseline/best.tsv", "profile_summary.tsv"))
        inputs.extend(archive / "batches" / p / "first_wave_gate.tsv" for p in ("batch_010", "batch_017"))
        hashes.update({p: digest(p) for p in inputs})
        model = open_culture(source)
        base = load_vector(model, source / "F16_w1/baseline/best.tsv")
        grid = read(source / "F16_w1/profile_summary.tsv")
        before = sides(model, base, grid, original)
        sealed = {side_key(r): r for r in read(previous / "endpoint_status.tsv")}
        for row in before:
            old = sealed[side_key(row)]
            if row["status"] != old["status"] or row["reason"] != old["reason"]:
                raise ValueError("The sealed stage-one direction status did not replay")
            for k in ("retained_coordinate", "excluded_coordinate", "width"):
                if (row[k] == "") != (old[k] == "") or (old[k] and abs(float(row[k])-float(old[k])) > 1e-12):
                    raise ValueError("The sealed stage-one endpoint coordinates did not replay")
        print("Verified stage one and 36 frozen candidate pairs across the two review phases", flush=True)
        with ProcessPoolExecutor(max_workers=workers) as pool:
            jobs = [pool.submit(process_anchor, source, archive / "anchors" / name, output, tested[name])
                    for name, _, _ in COMPLETED]
            results = [job.result() for job in jobs]
        summaries = {summary["anchor"]: summary for summary, _ in results}
        pairs = [r for _, records in results for r in records]
        actions = {name: "Completed-anchor review" for name in summaries}
        after_full = {side_key(r): r for r in sides(model, base, grid, overlay(original, summaries))}
        print("All five completed anchors reached their stopping criteria", flush=True)
        gate_rows = []
        for name, _, _ in FIRST_WAVES:
            anchor = archive / "anchors" / name
            required = need_first_wave(tested[name], after_full)
            if required:
                summary, records = process_anchor(source, anchor, output, tested[name], first_wave=True)
                actions[name] = "First-wave review"
            else:
                summary, records = deferred_wave(anchor, tested[name])
                actions[name] = "Not needed"
            summaries[name] = summary
            pairs.extend(records)
            gate_rows.append(wave_projection(archive, name, summary, records, required))
            print("First-wave review", name, actions[name], f'{summary["verified"]}/{summary["processed"]}', flush=True)
        points = overlay(original, summaries)
        after = sides(model, base, grid, points)
        manifest = read(output / "approved_pairs.tsv")
        candidate_keys = {(r["anchor"], int(r["replicate"])) for r in manifest}
        pair_keys = {(r["anchor"], int(r["replicate"])) for r in pairs}
        limit = MAX_STARTS_PER_ARM * sum(a for _, _, a in approved)
        starts = list((output / "anchors").glob("*/*/*_admitted.tsv"))
        if (len(candidate_keys) != 36 or candidate_keys != pair_keys or len(pairs) != 36
                or len(starts) > limit or len(starts) != sum(int(r["new_starts"]) for r in pairs)):
            raise ValueError("Second-stage frozen pair allocation or start accounting failed")
        if any(digest(p) != h for p, h in hashes.items()):
            raise ValueError("A sealed input changed during recovery")
        write(output / "tested_values.tsv", points)
        write(output / "endpoint_status.tsv", after)
        write(output / "pair_recovery.tsv", pairs)
        write(output / "wave_gate_review.tsv", gate_rows)
        write(output / "anchor_changes.tsv", [
            dict(anchor=name, parameter=r["parameter"], value=r["fixed_value"], action=actions[name],
                 **{f"{prefix}_{k}": p[k] for prefix, p in (("stage1", tested[name]), ("current", r))
                    for k in SUMMARY_KEYS})
            for name, r in summaries.items()
        ])
        write_evidence(output, read(previous / "direction_evidence.tsv"), before, after, tested,
                       points, summaries, actions)
        write(output / "input_receipt.tsv", [
            dict(source=str(p.relative_to(source.parent)), sha256=checksum) for p, checksum in sorted(hashes.items())
        ])
        write(output / "run_receipt.tsv", [dict(
            status="Complete", approved_pairs=len(manifest), approved_arms=limit // MAX_STARTS_PER_ARM,
            start_limit=limit, new_starts=len(starts),
            processed_pairs=sum(r["outcome"] == "Replayed" for r in pairs),
            recovered_pairs=sum(r["final_status"] == "verified" for r in pairs),
            changed_anchor_decisions=sum(r["decision"] != tested[name]["decision"] for name, r in summaries.items()),
            first_wave_reviews=sum(r["recovery_needed"] for r in gate_rows),
            additional_fit_cpu_seconds=sum(float(r["fit_cpu_seconds"]) for r in pairs),
            additional_recovery_cpu_seconds=sum(float(r["replay_cpu_seconds"]) for r in pairs),
            directions_reviewed=20,
        )])
        print(f"Archived stage two with {len(starts)} new starts and all 20 evidence directions", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "archive", "previous", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--workers", type=int, choices=(1, 2, 3, 4), default=4)
    args = parser.parse_args()
    run(args.source.resolve(), args.archive.resolve(), args.previous.resolve(), args.output.resolve(), args.workers)

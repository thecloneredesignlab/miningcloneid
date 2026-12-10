"""Recover only the approved V7 pairs and update the endpoint evidence ledger."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import fcntl
from hashlib import sha256
import math
from pathlib import Path
from time import process_time

import numpy as np

from fit import fit
from records import digest, read, write
from support_bootstrap import (
    NEST, TOTAL, WAVE, bound, choose_start, exact_score, load_vector, mapping, open_culture,
    outcomes, qualified, saved, summarize_draws,
)
from support_endpoints import direction


# Anchor, expected failed pairs, expected failed arms.
APPROVED = (
    ("b020_4_lam_max", 5, 5),
    ("b012_1_p_misseg", 4, 4),
    ("b008_2_k_o_mis", 3, 4),
    ("b004_2_p_wgd", 5, 6),
    ("b023_4_buffer_smax", 4, 4),
    ("b023_3_buffer_beta", 4, 4),
    ("b022_2_buffer_n_exp", 4, 4),
    ("b014_2_alpha_o2", 4, 4),
    ("b015_2_gamma_growth", 4, 4),
    ("b006_2_O2_crit", 4, 4),
)
ARMS = ("restricted", "unrestricted")
FOLLOWUP = {
    ("p_misseg", "Lower"), ("buffer_smax", "Upper"), ("buffer_beta", "Upper"),
    ("buffer_n_exp", "Upper"), ("mu_hp", "Upper"), ("n_O", "Lower"), ("n_O", "Upper"),
}
MAX_STARTS_PER_ARM = 2


def failed_arms(pair):
    return [arm for arm in ARMS if pair[f"{arm}_reproduced"] != "True"]


def frozen_observations(model, folder, expected_hash):
    path = folder / "observations.tsv"
    if digest(path) != expected_hash:
        raise ValueError(f"Saved observations failed their hash: {folder.name}")
    rows = read(path)
    keys = [(kind, event, "") for kind, events in (
        ("log_count", model.events), ("dead", [model.events[i] for i in model.dr])
    ) for event in events]
    keys.extend(("karyotype", model.events[i], str(k + 22))
                for i in model.kr for k in range(model.kary.shape[1]))
    if [(r["readout"], r["event"], r["bin"]) for r in rows] != keys:
        raise ValueError("Frozen observation identities or chromosome bins differ")
    v = np.array([float(r["value"]) for r in rows])
    n, m = len(model.events), len(model.dr)
    counts, death, kary = v[:n], v[n:n + m], v[n + m:].reshape(model.kary.shape)
    if (not np.isfinite(v).all() or np.any(death < 0) or np.any(death > model.eligible)
            or np.any(kary < 0) or np.any(kary != np.floor(kary))
            or not np.array_equal(kary.sum(axis=1), model.kary.sum(axis=1))):
        raise ValueError("Archived observations violate the registered draw contract")
    return counts, death, kary


def still_possible(anchor, design, ledger, pending, *, total=TOTAL):
    """Test whether any remaining recovery can change the archived decision."""
    if not pending:
        return False
    threshold = float(design["observed_rise"])
    for statistic in (math.nextafter(threshold, -math.inf), threshold):
        hypothetical = [
            dict(row, status="verified", statistic=statistic) if int(row["replicate"]) in pending else row
            for row in ledger.values()
        ]
        if summarize_draws(anchor, design, hypothetical, total=total)["decision"] != "Inconclusive":
            return True
    return False


def recover_arm(model, arm, banks, fixed, generator, baseline, scale, output):
    bank = banks[arm]
    other = ARMS[1] if arm == ARMS[0] else ARMS[0]
    constraints = fixed if arm == "restricted" else {}
    for i in range(1, MAX_STARTS_PER_ARM + 1):
        label = f"Same-draw priority recovery {i}"
        admit = output / f"{arm}_{i}_admitted.tsv"
        result = output / f"{arm}_{i}_result.tsv"
        if result.is_file():
            bank.extend(read(result))
        elif not admit.is_file() and not qualified(model, bank)[1]:
            feasible = sorted((r for r in bank if float(r["margin"]) >= 0), key=lambda r: float(r["loss"]))
            opposite, _ = qualified(model, banks[other])
            seeds = [saved(model, r) for r in feasible]
            if opposite is not None:
                seeds.append(saved(model, opposite))
            start = choose_start(model, [*seeds, generator, baseline], constraints, bank)
            if start is None:
                break
            write(admit, [dict(arm=arm, start=i, **dict(zip(model.par.names, start)))])
            record = fit(model, start, 16, 1, constraints, label, coordinate_scales=scale, max_iterations=220)
            write(result, [record])
            bank.append(record)
        if qualified(model, bank)[1]:
            break


def recover_pair(model, folder, output, original, fixed, generator, baseline, scale):
    begin = process_time()
    observations = frozen_observations(model, folder, original["dataset_hash"])
    banks = {arm: read(folder / f"{arm}.tsv") for arm in ARMS}
    eligible = failed_arms(original)
    for arm, bank in banks.items():
        if qualified(model, bank)[1] != (arm not in eligible):
            raise ValueError(f"Saved failure flags do not match the V7 start-agreement gate: {folder.name}")
    with bound(model, observations):
        for arm in eligible:
            recover_arm(model, arm, banks, fixed, generator, baseline, scale, output)
        (rr, r_ok), (uu, u_ok) = (qualified(model, banks[arm]) for arm in ARMS)
        signed = floor = replay_error = ""
        nested = False
        if rr is not None and uu is not None:
            xr, xu = saved(model, rr), saved(model, uu)
            if any(xr[j] != v for j, v in fixed.items()):
                raise ValueError("Recovered restricted fit moved the frozen coordinate")
            r_score, re, _ = exact_score(model, xr)
            u_score, ue, _ = exact_score(model, xu)
            signed = r_score - u_score
            lo_r, lo_u = (min(float(t["loss"]) for t in banks[arm] if float(t["margin"]) >= 0)
                          for arm in ARMS)
            floor = lo_r - lo_u
            replay_error = max(re, ue, abs(r_score - float(rr["loss"])), abs(u_score - float(uu["loss"])))
            nested = min(signed, floor) >= -NEST and replay_error < 1e-6
            nested &= min(model.supply(xr)[0]) >= 0 and min(model.supply(xu)[0]) >= 0
    valid = r_ok and u_ok and nested
    fit_results = [read(p)[0] for p in output.glob("*_result.tsv")]
    return dict(
        original, status="verified" if valid else "unresolved", statistic=max(0, signed) if valid else "",
        signed=signed, restricted_reproduced=r_ok, unrestricted_reproduced=u_ok, nested=nested,
        floor_delta=floor, replay_error=replay_error,
        recovery_starts=len(list(output.glob("*_admitted.tsv"))),
        recovery_fit_cpu_seconds=sum(float(row["cpu"]) for row in fit_results),
        recovery_cpu_seconds=process_time() - begin,
    )


def pair_record(name, parameter, rep, original, current, outcome):
    return dict(
        anchor=name, parameter=parameter, replicate=rep, eligible_arms=",".join(failed_arms(original)),
        dataset_sha256=original["dataset_hash"], outcome=outcome, final_status=current["status"],
        statistic=current["statistic"], restricted_reproduced=current["restricted_reproduced"],
        unrestricted_reproduced=current["unrestricted_reproduced"], nested=current["nested"],
        floor_delta=current["floor_delta"], replay_error=current["replay_error"],
        new_starts=current.get("recovery_starts", 0),
        fit_cpu_seconds=current.get("recovery_fit_cpu_seconds", 0),
        replay_cpu_seconds=current.get("recovery_cpu_seconds", 0),
    )


def process_anchor(source, original_anchor, output, old, first_wave=False, *, total=TOTAL, recovery_order=None):
    name = original_anchor.name
    place = output / "anchors" / name
    design, = read(original_anchor / "design.tsv")
    model = open_culture(source)
    flow_hash = sha256(model.mass.tobytes()).hexdigest()
    if flow_hash != design["flow_hash"] or digest(original_anchor / "generator.tsv") != design["generator_hash"]:
        raise ValueError(f"Frozen anchor input verification failed: {name}")
    if digest(original_anchor / "seeds.tsv") != design["seed_hash"]:
        raise ValueError(f"Frozen seed ledger changed: {name}")
    x = load_vector(model, original_anchor / "generator.tsv")
    base = load_vector(model, source / "F16_w1/baseline/best.tsv")
    objective_scale = np.array([float(r["scale"]) for r in read(original_anchor / "solver_scaling.tsv")])
    fixed = mapping(model, design["parameter"], float(design["coordinate"]), x)
    original = {int(r["replicate"]): r for r in outcomes(original_anchor)}
    expected = WAVE if first_wave else total
    if set(original) != set(range(1, expected + 1)):
        raise ValueError(f"The original replicate indices do not match their release: {name}")
    ledger = original.copy()
    before = summarize_draws(name, design, list(original.values()), total=total)
    if any(str(before[k]) != str(old[k]) for k in ("verified", "unresolved", "unrun", "exceedances", "decision")):
        raise ValueError(f"Pair ledger does not reproduce the sealed summary: {name}")
    pending = set()
    failures = {rep for rep, row in original.items() if row["status"] == "unresolved"}
    order = sorted(failures) if recovery_order is None else tuple(recovery_order)
    if len(order) != len(failures) or set(order) != failures:
        raise ValueError("The recovery order must contain exactly the unresolved pairs")
    for rep in order:
        receipt = place / f"{rep:03d}" / "recovery.tsv"
        if receipt.is_file():
            ledger[rep], = read(receipt)
        else:
            pending.add(rep)
    records = []
    for rep in order:
        row = original[rep]
        decision = summarize_draws(name, design, list(ledger.values()), total=total)["decision"]
        verified = sum(r["status"] == "verified" for r in ledger.values())
        if rep not in pending:
            outcome = "Replayed"
        elif first_wave and verified >= 23:
            outcome = "Stopped after first-wave quality recovered"
        elif first_wave and verified + len(pending) < 23:
            outcome = "Stopped when first-wave quality could not recover"
        elif not first_wave and decision != "Inconclusive":
            outcome = "Stopped after decisive result"
        elif not first_wave and not still_possible(name, design, ledger, pending, total=total):
            outcome = "Stopped when remaining outcomes could not change decision"
        else:
            out = place / f"{rep:03d}"
            receipt = recover_pair(model, original_anchor / "draws" / f"{rep:03d}", out, row,
                                   fixed, x, base, objective_scale)
            write(out / "recovery.tsv", [receipt])
            ledger[rep] = receipt
            outcome = "Replayed"
            print(name, rep, receipt["status"], f'{receipt["recovery_starts"]} starts', flush=True)
        pending.discard(rep)
        records.append(pair_record(name, design["parameter"], rep, row, ledger[rep], outcome))
    after = summarize_draws(name, design, list(ledger.values()), total=total)
    after["core_hours"] += sum(float(r["replay_cpu_seconds"]) for r in records) / 3600
    return after, records


def preflight(archive, output, tested, approved=APPROVED, first_waves=()):
    closed, = read(archive / "endpoint_search_complete.tsv")
    if closed != {"batches": "27", "status": "Registered endpoint search finished"}:
        raise ValueError("The original V7 endpoint ledger has not been sealed at batch 27")
    manifest = []
    inputs = [archive / p for p in ("endpoint_search_complete.tsv", "tested_values.tsv", "endpoint_status.tsv")]
    for name, expected_pairs, expected_arms in approved:
        anchor = archive / "anchors" / name
        rows = outcomes(anchor)
        pairs = [p for p in rows if p["status"] == "unresolved"]
        expected = WAVE if name in first_waves else TOTAL
        if (len(rows) != expected or len(pairs) != expected_pairs
                or sum(len(failed_arms(p)) for p in pairs) != expected_arms
                or tested[name]["decision"] != "Inconclusive"):
            raise ValueError(f"The approved frozen selection differs from the archived ledger: {name}")
        for p in pairs:
            if p["nested"] != "True" or not failed_arms(p):
                raise ValueError("Only reproduction failures with an archived nested fit were approved")
            folder = anchor / "draws" / f'{int(p["replicate"]):03d}'
            observation = folder / "observations.tsv"
            if digest(observation) != p["dataset_hash"]:
                raise ValueError("Frozen observation hash failed before release")
            inputs.extend((observation, folder / "pair.tsv", *(folder / f"{arm}.tsv" for arm in ARMS)))
            manifest.append(dict(anchor=name, replicate=p["replicate"],
                                 failed_arms=",".join(failed_arms(p)), dataset_sha256=p["dataset_hash"]))
        inputs.extend(anchor / p for p in ("design.tsv", "generator.tsv", "seeds.tsv", "solver_scaling.tsv"))
    if (len(manifest) != sum(p for _, p, _ in approved)
            or sum(len(r["failed_arms"].split(",")) for r in manifest) != sum(a for _, _, a in approved)):
        raise AssertionError("The frozen pair and arm totals do not match the authorization")
    write(output / "approved_pairs.tsv", manifest)
    return {p: digest(p) for p in inputs}


def materials(model, base, archive, point):
    candidate = archive / "anchors" / point["anchor"] / "generator.tsv"
    if not candidate.is_file():
        return "", ""
    delta = load_vector(model, candidate) - base
    shifts = [(name, float(d)) for name, d in zip(model.par.names, delta) if name != point["parameter"]]
    mechanisms = set(model.par.names[:14])
    main = sorted((x for x in shifts if x[0] in mechanisms), key=lambda x: -abs(x[1]))[:2]
    nuisance = max((x for x in shifts if x[0] not in mechanisms), key=lambda x: abs(x[1]))
    return ", ".join(f"{p} {d:+.6g}" for p, d in main), f"{nuisance[0]} {nuisance[1]:+.6g}"


def update_evidence(model, base, archive, before, after, original_points, final_points, sensitivity, output):
    chosen = {name for name, _, _ in APPROVED}
    original = {p["anchor"]: p for p in original_points}
    new_sides = {(r["parameter"], r["side"]): r for r in after}
    tolerance = {(r["parameter"], r["side"]): r["inside_value"] for r in read(sensitivity / "ranges.tsv")
                 if r["readout"] == "joint" and float(r["tolerance_factor"]) == 1}
    matched = {(r["anchor"], r["mode"]): float(r["count"]) for r in read(sensitivity / "matched_comparison.tsv")
               if r["count"]}
    direct_anchors = {("p_misseg", "Lower"): "b025_2_p_misseg", ("buffer_beta", "Upper"): "b002_1_buffer_beta"}
    evidence = []
    for old in before:
        if old["status"] != "Unresolved":
            continue
        key = old["parameter"], old["side"]
        final = new_sides[key]
        sign = -1 if key[1] == "Lower" else 1
        points = [p for p in final_points if p["parameter"] == key[0]
                  and sign * (float(p["coordinate"]) - float(old["estimate_coordinate"])) > 1e-8]
        changed = [p for p in points if p["decision"] != original[p["anchor"]]["decision"]]
        reviewed = [p for p in points if p["anchor"] in chosen]
        retained = [p for p in points if p["decision"] == "Retained"
                    and sign * (float(p["coordinate"]) - float(final["retained_coordinate"])) <= 1e-8]
        representative = max(retained, key=lambda p: sign * float(p["coordinate"])) if retained else min(
            points, key=lambda p: float(p["observed_rise"]) if p.get("observed_rise") else math.inf)
        shift, nuisance = materials(model, base, archive, representative)
        direct = ""
        if key in direct_anchors:
            name = direct_anchors[key]
            fixed, refitted = (100 * matched[name, mode] for mode in
                               ("Other parameters fixed", "Other parameters refitted"))
            direct = f"Matched largest count change reduced from {fixed:.2f}% to {refitted:.2f}%"
        evidence.append(dict(
            parameter=key[0], side=key[1],
            priority="Stage one" if reviewed else ("Second stage proposed" if key in FOLLOWUP else "Defer"),
            original_status=old["status"], current_status=final["status"],
            original_reason=old["reason"], current_reason=final["reason"],
            original_retained=old["retained"], current_retained=final["retained"],
            original_excluded=old["excluded"], current_excluded=final["excluded"],
            original_normalized_width=old["width"], current_normalized_width=final["width"],
            reviewed_anchor=",".join(p["anchor"] for p in reviewed),
            changed_anchor=",".join(p["anchor"] for p in changed),
            fixed_other_primary_tolerance_endpoint=tolerance[key],
            excluded_anchors=sum(p["decision"] == "Excluded" for p in points),
            retained_anchors=sum(p["decision"] == "Retained" for p in points),
            inconclusive_anchors=sum(p["decision"] == "Inconclusive" for p in points),
            original_reviewed_decision=",".join(original[p["anchor"]]["decision"] for p in reviewed),
            current_reviewed_decision=",".join(p["decision"] for p in reviewed),
            current_reviewed_exceedances=",".join(str(p["exceedances"]) for p in reviewed),
            current_reviewed_unresolved=",".join(str(p["unresolved"]) for p in reviewed),
            current_reviewed_unrun=",".join(str(p["unrun"]) for p in reviewed),
            representative_anchor=representative["anchor"], representative_value=representative["fixed_value"],
            representative_score_rise=representative["observed_rise"],
            representative_decision=representative["decision"], direct_matched_evidence=direct,
            representative_mechanism_co_movement_normalized=shift,
            representative_observation_co_movement_normalized=nuisance,
            interpretation=("Matched prediction evidence available" if direct else
                            "Shallow refitted profile under the joint observation model" if not reviewed
                            and key not in FOLLOWUP else "Refitted parameter co-movement is a candidate for compensation"),
        ))
    if len(evidence) != 20:
        raise ValueError("The update must preserve the 20 original unresolved directions")
    write(output / "direction_evidence.tsv", evidence)


def run(source, archive, output, workers):
    output.mkdir(parents=True, exist_ok=True)
    with (output / ".stage1.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        original_points = read(archive / "tested_values.tsv")
        tested = {r["anchor"]: r for r in original_points}
        hashes = preflight(archive, output, tested)
        model = open_culture(source)
        baseline_file = source / "F16_w1/baseline/best.tsv"
        grid_file = source / "F16_w1/profile_summary.tsv"
        sensitivity = source.parent / "20261129_v7_one_parameter_refinement_01"
        base, grid = load_vector(model, baseline_file), read(grid_file)
        hashes.update({file: digest(file) for file in (
            baseline_file, grid_file, sensitivity / "ranges.tsv", sensitivity / "matched_comparison.tsv"
        )})
        before = read(archive / "endpoint_status.tsv")
        computed_before = [
            direction(model, r["parameter"], base, grid, original_points, r["side"] == "Lower") for r in before
        ]
        for a, b in zip(before, computed_before):
            if any(b[k] != a[k] for k in ("status", "reason")):
                raise ValueError("The original endpoint selection cannot be reproduced")
            if any((a[k] == "") != (b[k] == "") or (a[k] and abs(float(a[k]) - float(b[k])) > 1e-12)
                   for k in ("retained_coordinate", "excluded_coordinate", "width")):
                raise ValueError("The original endpoint selection cannot be reproduced")
        print("Verified 41 frozen pairs, 43 affected fit arms, and the original endpoint ledger", flush=True)
        with ProcessPoolExecutor(max_workers=workers) as pool:
            jobs = [pool.submit(process_anchor, source, archive / "anchors" / name, output, tested[name])
                    for name, _, _ in APPROVED]
            results = [job.result() for job in jobs]
        anchors = {r["anchor"]: r for r, _ in results}
        pairs = [r for _, group in results for r in group]
        admitted = list((output / "anchors").rglob("*_admitted.tsv"))
        if len(admitted) > 86 or sum(int(p["new_starts"]) for p in pairs) != len(admitted):
            raise ValueError("The 86-start authorization or its accounting failed")
        for p, checksum in hashes.items():
            if digest(p) != checksum:
                raise ValueError("An immutable analysis input changed during follow-up")
        final_points = [dict(r, **anchors.get(r["anchor"], {})) for r in original_points]
        after = [direction(model, r["parameter"], base, grid, final_points, r["side"] == "Lower") for r in before]
        write(output / "tested_values.tsv", final_points)
        write(output / "endpoint_status.tsv", after)
        write(output / "pair_recovery.tsv", pairs)
        write(output / "anchor_changes.tsv", [
            dict(anchor=name, parameter=r["parameter"], value=r["fixed_value"],
                 **{f"{prefix}_{k}": p[k] for prefix, p in (("original", tested[name]), ("current", r))
                    for k in ("decision", "verified", "unresolved", "unrun", "exceedances", "p_lower",
                              "p_upper", "mc_lower", "mc_upper")})
            for name, r in anchors.items()
        ])
        update_evidence(model, base, archive, before, after, original_points, final_points, sensitivity, output)
        write(output / "input_receipt.tsv", [
            dict(source=str(p.relative_to(source.parent)), sha256=checksum) for p, checksum in sorted(hashes.items())
        ])
        write(output / "run_receipt.tsv", [dict(
            status="Complete", approved_pairs=41, approved_arms=43, start_limit=86, new_starts=len(admitted),
            processed_pairs=sum(p["outcome"] == "Replayed" for p in pairs),
            recovered_pairs=sum(p["final_status"] == "verified" for p in pairs),
            changed_anchor_decisions=sum(r["decision"] != tested[name]["decision"] for name, r in anchors.items()),
            additional_fit_cpu_seconds=sum(float(p["fit_cpu_seconds"]) for p in pairs),
            additional_recovery_cpu_seconds=sum(float(p["replay_cpu_seconds"]) for p in pairs),
            directions_reviewed=20,
        )])
        print(f"Archived the stage-one overlay and all 20 direction records with {len(admitted)} new starts", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "archive", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--workers", type=int, choices=(1, 2, 3, 4), default=4)
    args = parser.parse_args()
    run(args.source.resolve(), args.archive.resolve(), args.output.resolve(), args.workers)

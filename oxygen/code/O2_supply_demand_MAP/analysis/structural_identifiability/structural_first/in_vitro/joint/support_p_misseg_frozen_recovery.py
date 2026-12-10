"""Recover only failed arms from the frozen 399-pair lower p_misseg review."""

import argparse
import fcntl
from pathlib import Path

from records import digest, read, write
from support_alpha_recovery import verify_hashes
from support_bootstrap import load_vector, open_culture, outcomes
from support_p_misseg_independent import ANCHOR, REPLICATES, update_evidence
from support_priority_recovery import MAX_STARTS_PER_ARM, failed_arms, process_anchor
from support_priority_recovery_stage2 import sides
from support_priority_recovery_stage3 import replay_sides


APPROVED = {
    58: "unrestricted", 62: "restricted", 70: "unrestricted", 88: "restricted", 93: "unrestricted",
    151: "restricted", 297: "unrestricted", 324: "unrestricted", 388: "restricted",
}


def verify_archive(previous, manifest):
    for line in manifest.read_text().splitlines():
        checksum, relative = line.split("  ", 1)
        if digest(previous / relative) != checksum:
            raise ValueError(f"The sealed pair archive changed: {relative}")


def approved_pairs(anchor, *, approved=APPROVED, total=REPLICATES):
    draws = outcomes(anchor)
    failures = {int(row["replicate"]): row for row in draws if row["status"] == "unresolved"}
    if (len(draws) != total or set(failures) != approved.keys()
            or len(read(anchor / "seeds.tsv")) != total):
        raise ValueError("The frozen ledger does not contain exactly the approved failures")
    pairs = []
    for replicate, arm in approved.items():
        row = failures[replicate]
        folder = anchor / "draws" / f"{replicate:03d}"
        if (failed_arms(row) != [arm] or row["nested"] != "True"
                or digest(folder / "observations.tsv") != row["dataset_hash"]):
            raise ValueError(f"Frozen pair verification failed: {replicate:03d}")
        fits = read(folder / f"{arm}.tsv")
        pairs.append(dict(replicate=replicate, arm=arm, dataset_sha256=row["dataset_hash"],
                          max_archived_start_cpu_seconds=max(float(fit["cpu"]) for fit in fits),
                          max_additional_starts=MAX_STARTS_PER_ARM))
    return sorted(pairs, key=lambda row: (row["max_archived_start_cpu_seconds"], row["replicate"]))


def run(source, stage3, previous, stage3_manifest, previous_manifest, output):
    output.mkdir(parents=True, exist_ok=True)
    with (output / ".frozen-recovery.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if (output / "run_receipt.tsv").exists():
            raise ValueError("The frozen recovery already completed")
        manifests = {path: digest(path) for path in (stage3_manifest, previous_manifest)}
        verify_hashes(source, stage3, stage3_manifest)
        verify_archive(previous, previous_manifest)
        receipt, = read(previous / "run_receipt.tsv")
        old, = read(previous / "anchor_results.tsv")
        anchor = previous / "anchors" / ANCHOR
        historical, = read(previous / "historical_199_summary.tsv")
        if (receipt["status"] != "Complete" or receipt["unresolved_directions"] != "17"
                or old["anchor"] != ANCHOR or old["decision"] != "Inconclusive"
                or old["processed"] != str(REPLICATES) or old["exceedances"] != "3"
                or old["seed_hash"] == historical["seed_hash"]):
            raise ValueError("The sealed independent 399-pair review is required")
        eligible = approved_pairs(anchor)
        write(output / "approved_pairs.tsv", eligible)
        write(output / "before_recovery_399_summary.tsv", [old])
        write(output / "historical_199_summary.tsv", [historical])
        order = [row["replicate"] for row in eligible]
        print(f"Verified nine frozen failed arms. Recovery order: {order}", flush=True)

        points = read(previous / "tested_values.tsv")
        model = open_culture(source)
        base = load_vector(model, source / "F16_w1/baseline/best.tsv")
        grid = read(source / "F16_w1/profile_summary.tsv")
        before = sides(model, base, grid, points)
        replay_sides(previous, before)
        result, pairs = process_anchor(source, anchor, output, old, total=REPLICATES, recovery_order=order)
        starts = list((output / "anchors").glob("*/*/*_admitted.tsv"))
        if ([int(row["replicate"]) for row in pairs] != order
                or any(row["eligible_arms"] != APPROVED[int(row["replicate"])]
                       or int(row["new_starts"]) > MAX_STARTS_PER_ARM for row in pairs)
                or len(starts) != sum(int(row["new_starts"]) for row in pairs) or len(starts) > 18
                or any(not path.name.startswith(APPROVED[int(path.parent.name)] + "_") for path in starts)
                or result["processed"] != REPLICATES or result["decision"] not in {"Excluded", "Inconclusive"}):
            raise ValueError("The recovery exceeded the approved 399-pair allocation")
        valid_non_exceedances = sum(row["final_status"] == "verified"
                                    and float(row["statistic"]) < float(old["observed_rise"]) for row in pairs)
        if valid_non_exceedances != int(result["decision"] == "Excluded"):
            raise ValueError("The recovery did not stop at the first verified non-exceedance")
        if any(digest(path) != checksum for path, checksum in manifests.items()):
            raise ValueError("The sealed manifests changed during the recovery")
        verify_archive(previous, previous_manifest)
        verify_hashes(source, stage3, stage3_manifest)

        updated = [result if p["anchor"] == ANCHOR and result["decision"] == "Excluded" else p for p in points]
        after = sides(model, base, grid, updated)
        write(output / "pair_recovery.tsv", pairs)
        write(output / "calibration.tsv", [result])
        write(output / "tested_values.tsv", updated)
        write(output / "endpoint_status.tsv", after)
        update_evidence(previous, output, before, after, updated, result, phase="frozen_recovery")
        write(output / "run_receipt.tsv", [dict(
            status="Complete", denominator=REPLICATES, approved_pairs=len(eligible),
            attempted_pairs=sum(row["outcome"] == "Replayed" for row in pairs),
            recovered_pairs=sum(row["final_status"] == "verified" for row in pairs),
            recovered_non_exceedances=valid_non_exceedances, starts=len(starts), decision=result["decision"],
            stop_reason=("First verified non-exceedance" if valid_non_exceedances else "Approved recovery exhausted"),
            recovery_cpu_seconds=sum(float(row["replay_cpu_seconds"]) for row in pairs),
            directions_reviewed=17, unresolved_directions=sum(r["status"] == "Unresolved" for r in after),
            new_bootstrap_datasets=0, buffer_beta_new_pairs=0, mu_hp_new_pairs=0,
            original_manifest_sha256=manifests[previous_manifest],
        )])
        print(f"Frozen recovery finished after {len(starts)} starts. Decision: {result['decision']}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    fields = ("source", "stage3", "previous", "stage3_manifest", "previous_manifest", "output")
    for field in fields:
        parser.add_argument(field, type=Path)
    args = parser.parse_args()
    run(*(getattr(args, field).resolve() for field in fields))

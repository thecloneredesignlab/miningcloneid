"""Recover only the approved failed arms at the frozen lower O2_crit anchor."""

import argparse
import fcntl
from pathlib import Path

from records import digest, read, write
from support_alpha_recovery import verify_hashes
from support_bootstrap import TOTAL, load_vector, open_culture
from support_o2_crit_lower import ANCHOR, COORDINATE, TARGET
from support_p_misseg_frozen_recovery import approved_pairs, verify_archive
from support_p_misseg_independent import update_evidence
from support_priority_recovery import MAX_STARTS_PER_ARM, process_anchor
from support_priority_recovery_stage2 import sides
from support_priority_recovery_stage3 import replay_sides


APPROVED = {
    96: "restricted", 100: "restricted", 147: "restricted",
    169: "unrestricted", 175: "unrestricted", 177: "restricted",
}


def run(source, stage3, previous, stage3_manifest, previous_manifest, output):
    output.mkdir(parents=True, exist_ok=True)
    with (output / ".o2-crit-recovery.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if (output / "run_receipt.tsv").exists():
            raise ValueError("The frozen O2_crit recovery already completed")
        manifests = {path: digest(path) for path in (stage3_manifest, previous_manifest)}
        verify_hashes(source, stage3, stage3_manifest)
        verify_archive(previous, previous_manifest)
        receipt, = read(previous / "run_receipt.tsv")
        old, = read(previous / "anchor_results.tsv")
        if ((receipt["status"], receipt["unresolved_directions"]) != ("Complete", "16")
                or (old["anchor"], old["parameter"], old["decision"]) != (ANCHOR, TARGET[0], "Inconclusive")
                or float(old["coordinate"]) != COORDINATE
                or (old["processed"], old["unresolved"], old["exceedances"]) != (str(TOTAL), "6", "0")):
            raise ValueError("The sealed O2_crit single-anchor review is required")
        anchor = previous / "anchors" / ANCHOR
        eligible = approved_pairs(anchor, approved=APPROVED, total=TOTAL)
        order = [row["replicate"] for row in eligible]
        write(output / "approved_pairs.tsv", eligible)
        write(output / "before_recovery_summary.tsv", [old])
        print(f"Verified six frozen failed arms. Recovery order: {order}", flush=True)

        points = read(previous / "tested_values.tsv")
        model = open_culture(source)
        base = load_vector(model, source / "F16_w1/baseline/best.tsv")
        grid = read(source / "F16_w1/profile_summary.tsv")
        before = sides(model, base, grid, points)
        replay_sides(previous, before)
        result, pairs = process_anchor(source, anchor, output, old, total=TOTAL, recovery_order=order)
        starts = list((output / "anchors").glob("*/*/*_admitted.tsv"))
        if ([int(row["replicate"]) for row in pairs] != order
                or any(row["eligible_arms"] != APPROVED[int(row["replicate"])]
                       or int(row["new_starts"]) > MAX_STARTS_PER_ARM for row in pairs)
                or len(starts) != sum(int(row["new_starts"]) for row in pairs) or len(starts) > 12
                or any(not path.name.startswith(APPROVED[int(path.parent.name)] + "_") for path in starts)
                or result["processed"] != TOTAL or result["decision"] not in {"Excluded", "Inconclusive"}):
            raise ValueError("The O2_crit recovery exceeded the approved allocation")
        verified = [row for row in pairs if row["final_status"] == "verified"]
        non_exceedances = sum(float(row["statistic"]) < float(old["observed_rise"]) for row in verified)
        if (non_exceedances > 3 or (non_exceedances == 3) != (result["decision"] == "Excluded")):
            raise ValueError("The recovery did not respect the three-non-exceedance stop")
        if any(digest(path) != checksum for path, checksum in manifests.items()):
            raise ValueError("The sealed manifests changed during recovery")
        verify_archive(previous, previous_manifest)
        verify_hashes(source, stage3, stage3_manifest)

        updated = [result if p["anchor"] == ANCHOR else p for p in points]
        after = sides(model, base, grid, updated)
        write(output / "pair_recovery.tsv", pairs)
        write(output / "calibration.tsv", [result])
        write(output / "tested_values.tsv", updated)
        write(output / "endpoint_status.tsv", after)
        update_evidence(previous, output, before, after, updated, result, phase="o2_crit_frozen_recovery",
                        target=TARGET, tracked_directions=16)
        attempted = sum(row["outcome"] == "Replayed" for row in pairs)
        if non_exceedances == 3:
            stop = "Three verified non-exceedances established exclusion"
        elif attempted < len(eligible):
            stop = "The remaining recoveries could not establish exclusion"
        else:
            stop = "Approved recovery exhausted"
        write(output / "run_receipt.tsv", [dict(
            status="Complete", denominator=TOTAL, approved_pairs=len(eligible), attempted_pairs=attempted,
            recovered_pairs=len(verified), recovered_non_exceedances=non_exceedances, starts=len(starts),
            decision=result["decision"], stop_reason=stop,
            recovery_cpu_seconds=sum(float(row["replay_cpu_seconds"]) for row in pairs),
            directions_reviewed=16, unresolved_directions=sum(row["status"] == "Unresolved" for row in after),
            new_bootstrap_datasets=0, buffer_beta_new_pairs=0, mu_hp_new_pairs=0,
            original_manifest_sha256=manifests[previous_manifest],
        )])
        print(f"O2_crit frozen recovery finished after {len(starts)} starts. Decision: {result['decision']}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    fields = ("source", "stage3", "previous", "stage3_manifest", "previous_manifest", "output")
    for field in fields:
        parser.add_argument(field, type=Path)
    args = parser.parse_args()
    run(*(getattr(args, field).resolve() for field in fields))

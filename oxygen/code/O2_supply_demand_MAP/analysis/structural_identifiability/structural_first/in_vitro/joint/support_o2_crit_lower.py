"""Calibrate the approved single lower O2_crit anchor on the frozen V7 inputs."""

import argparse
import fcntl
import os
from pathlib import Path

from records import digest, read, write
from support_alpha_recovery import verify_hashes
from support_bootstrap import TOTAL, load_vector, open_culture
from support_endpoints import native
from support_p_misseg_frozen_recovery import verify_archive
from support_p_misseg_independent import update_evidence
from support_priority_recovery_stage2 import side_key, sides
from support_priority_recovery_stage3 import calibrate, replay_sides


TARGET = ("O2_crit", "Lower")
ANCHOR = "o2_crit_lower_single_anchor"
COORDINATE = 0.9583333333333219


def run(source, archive, stage3, previous, stage3_manifest, previous_manifest, output):
    output.mkdir(parents=True, exist_ok=True)
    with (output / ".o2-crit.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if (output / "run_receipt.tsv").exists():
            raise ValueError("The O2_crit anchor review already completed")
        manifests = {path: digest(path) for path in (stage3_manifest, previous_manifest)}
        verify_hashes(source, stage3, stage3_manifest)
        verify_archive(previous, previous_manifest)
        receipt, = read(previous / "run_receipt.tsv")
        if (receipt["status"], receipt["decision"], receipt["unresolved_directions"]) != ("Complete", "Excluded", "16"):
            raise ValueError("The completed lower p_misseg recovery is required")

        model = open_culture(source)
        base = load_vector(model, source / "F16_w1/baseline/best.tsv")
        grid = read(source / "F16_w1/profile_summary.tsv")
        points = read(previous / "tested_values.tsv")
        before = sides(model, base, grid, points)
        replay_sides(previous, before)
        bracket = next(row for row in before if side_key(row) == TARGET)
        value = native(model, base, TARGET[0], COORDINATE)
        if (bracket["status"] != "Unresolved" or abs(float(bracket["candidate"]) - COORDINATE) > 1e-12
                or abs(value - 1.639428604462734) > 1e-12):
            raise ValueError("The sealed lower bracket does not match the approved anchor")
        prior_seed_paths = [
            *stage3.glob("anchors/*/seeds.tsv"),
            *previous.parent.glob("20261202_v7_buffer_beta_upper_midpoints_01/midpoint_*/anchors/*/seeds.tsv"),
            *previous.parent.glob("20261203_v7_p_misseg_lower_independent399_01/anchors/*/seeds.tsv"),
        ]
        workers = int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
        result, prep, reason = calibrate(
            model, source, archive, output, points, base, bracket, 0,
            anchor_name=ANCHOR, parameter=TARGET[0], coordinate=COORDINATE,
            additional_seed_paths=prior_seed_paths, workers=workers,
        )
        if result["processed"] + result["unrun"] != TOTAL:
            raise ValueError("The single anchor did not use the registered 199-pair denominator")
        if any(digest(path) != checksum for path, checksum in manifests.items()):
            raise ValueError("A frozen manifest changed during the O2_crit review")
        verify_hashes(source, stage3, stage3_manifest)
        verify_archive(previous, previous_manifest)
        updated = [*points, result]
        after = sides(model, base, grid, updated)
        write(output / "anchor_results.tsv", [result])
        write(output / "tested_values.tsv", updated)
        write(output / "endpoint_status.tsv", after)
        update_evidence(previous, output, before, after, updated, result,
                        phase="o2_crit_review", target=TARGET, tracked_directions=16)
        write(output / "run_receipt.tsv", [dict(
            status="Complete", anchor=ANCHOR, fixed_value=value, planned_pairs=TOTAL,
            processed_pairs=result["processed"], verified_pairs=result["verified"],
            unresolved_pairs=result["unresolved"], unrun_pairs=result["unrun"],
            exceedances=result["exceedances"], decision=result["decision"], stop_reason=reason,
            core_hours=prep + float(result["core_hours"]), workers=workers, directions_reviewed=16,
            unresolved_directions=sum(row["status"] == "Unresolved" for row in after),
            buffer_beta_new_pairs=0, mu_hp_new_pairs=0,
        )])
        print(f"Single lower O2_crit review complete. Decision: {result['decision']}. {reason}.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    fields = ("source", "archive", "stage3", "previous", "stage3_manifest", "previous_manifest", "output")
    for field in fields:
        parser.add_argument(field, type=Path)
    args = parser.parse_args()
    run(*(getattr(args, field).resolve() for field in fields))

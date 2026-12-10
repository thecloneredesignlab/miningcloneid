"""Check the V7 confirmation design without submitting jobs or fitting models."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from records import digest, read, write
import support_endpoint_confirmation as campaign


def plan_rows(specs, failure=""):
    return [dict(anchor=spec[0], denominator=spec[4], status="Observed fit unresolved" if spec[0] == failure else "Ready")
            for spec in specs]


class ConfirmationTests(unittest.TestCase):
    def test_registered_targets_and_budget(self):
        self.assertEqual(campaign.check_plan(), {("n_O", "Lower"), ("n_O", "Upper"), ("k_o_mis", "Upper"),
                                                ("mu_hp", "Upper"), ("p_mis_base", "Lower")})
        priority = campaign.make_manifest(plan_rows(campaign.PRIORITY))
        remaining = campaign.make_manifest(plan_rows(campaign.REMAINING))
        self.assertEqual((len(priority), len(remaining)), (19197, 19195))
        self.assertEqual(len(priority) + len(remaining) + campaign.K_RESERVE + campaign.P_RESERVE, 47990)
        self.assertEqual(sorted({r["task_id"] for r in priority}), list(range(1, 19198)))
        self.assertEqual(priority[12798]["replicate"], 12799)
        self.assertEqual(priority[12799]["replicate"], 1)

    def test_unqualified_anchor_is_not_in_manifest(self):
        failed = campaign.PRIORITY[0][0]
        manifest = campaign.make_manifest(plan_rows(campaign.PRIORITY, failure=failed))
        self.assertEqual(len(manifest), 6398)
        self.assertTrue(all(row["anchor"] != failed for row in manifest))

    def test_priority_submission_releases_remaining_before_collection(self):
        with TemporaryDirectory() as tmp:
            output = Path(tmp)
            prior = output / "prior"
            write(prior / "tested_values.tsv", [{"anchor": "Sealed control"}])
            known = plan_rows(campaign.PRIORITY)
            place = output / "priority/calibration"
            write(place / "prepared.tsv", known)
            write(output / "baseline_replay.tsv", [{"status": "Verified"}])
            context = (Path("source"), Path("archive"), Path("stage3"), prior, None, None, [])
            with (patch.object(campaign, "preflight"), patch.object(campaign, "sides", return_value=[]),
                  patch.object(campaign, "candidate_generators", return_value={}), patch.object(campaign, "check_seeds"),
                  patch.object(campaign, "schedule", side_effect=["1001", "1002", "1003"]) as submit):
                campaign.prepare_calibration(Path("root"), output, "priority", context)
            calls = [call.args[2:] for call in submit.call_args_list]
            self.assertEqual(calls, [("priority", "calibration", "pair"), ("remaining", "calibration", "prepare"),
                                     ("priority", "calibration", "collect")])
            self.assertEqual(submit.call_args_list[0].kwargs, {"tasks": 19197})
            self.assertEqual(submit.call_args_list[2].kwargs, {"dependency": "afterany:1001"})
            self.assertEqual(len(read(place / "array_task_manifest.tsv")), 19197)

    def test_k_reserve_uses_log_coordinate_midpoint_and_width_gate(self):
        row = dict(retained_coordinate=0.1, excluded_coordinate=0.13, width=0.03)
        self.assertAlmostEqual(campaign.k_midpoint(row), 0.115)
        for width in ("", 0.02, 0.05):
            self.assertIsNone(campaign.k_midpoint(dict(row, width=width)))
        self.assertIsNotNone(campaign.k_midpoint(dict(row, width=0.04)))

    def test_p_reserve_gate_is_worst_case_for_archived_failures(self):
        nonexceed = {"disposition": "Nonexceedance"}
        unresolved = {"disposition": "Unresolved"}
        exceedance = {"disposition": "Exceedance"}
        self.assertEqual(campaign.p_audit_gate([nonexceed] * 24 + [unresolved] * 4), (65, 4, True))
        self.assertEqual(campaign.p_audit_gate([nonexceed] * 23 + [unresolved] * 5), (65, 5, False))
        self.assertEqual(campaign.p_audit_gate([nonexceed] * 24 + [exceedance] * 4), (69, 0, True))
        self.assertEqual(campaign.p_audit_gate([nonexceed] * 23 + [exceedance] * 5), (70, 0, False))
        self.assertEqual(campaign.p_audit_gate([nonexceed] * 24, ineligible=4), (65, 4, True))

    def test_prior_seed_collision_is_rejected(self):
        with TemporaryDirectory() as tmp:
            output = Path(tmp) / "current"
            prior = output.parent / campaign.PREVIOUS
            path = "priority/calibration/work/n_o/anchors/n_o/seeds.tsv"
            for run in (prior, output):
                seeds = run / path
                write(seeds, [{"replicate": 1, "entropy": "101 102 103 104 1"}])
                write(seeds.with_name("design.tsv"), [{"seed_hash": digest(seeds)}])
            with self.assertRaisesRegex(ValueError, "Seed audit failed"):
                campaign.check_seeds(output, prior)


if __name__ == "__main__":
    unittest.main()

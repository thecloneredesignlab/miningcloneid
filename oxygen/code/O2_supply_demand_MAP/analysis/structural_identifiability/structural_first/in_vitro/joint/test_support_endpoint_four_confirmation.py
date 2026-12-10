"""Check the four-direction confirmation design without running HPC or fitting."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from records import digest, read, write
import support_endpoint_four_confirmation as campaign


def direction(retained, excluded, side="Upper", parameter="mu_hp"):
    return dict(parameter=parameter, side=side, status="Unresolved", width=abs(excluded - retained),
                retained_coordinate=retained, excluded_coordinate=excluded,
                estimate_coordinate=0.05 if side == "Upper" else 0.95)


def point(coordinate, decision="Inconclusive", anchor="Prior calibration"):
    return dict(parameter="mu_hp", coordinate=coordinate, decision=decision, anchor=anchor)


def prepared(specs):
    return [dict(anchor=spec[0], denominator=spec[4], status="Ready") for spec in specs]


class FourDirectionTests(unittest.TestCase):
    def test_registered_targets_and_pair_ceiling(self):
        self.assertEqual(campaign.check_plan(), {("n_O", "Lower"), ("k_o_mis", "Upper"),
                                                ("mu_hp", "Upper"), ("p_mis_base", "Lower")})
        priority = campaign.make_manifest(prepared(campaign.PRIORITY))
        remaining = campaign.make_manifest(prepared(campaign.REMAINING))
        self.assertEqual((len(priority), len(remaining)), (12799, 28795))
        self.assertEqual(len(priority) + len(remaining) + 4 * campaign.RESERVE_PAIRS, 67190)
        self.assertEqual(priority[-1]["replicate"], 12799)
        self.assertEqual(len({(r["anchor"], r["replicate"]) for r in remaining}), 28795)

    def test_priority_release_order(self):
        with TemporaryDirectory() as tmp:
            output = Path(tmp)
            prior = output / "prior"
            write(prior / "tested_values.tsv", [{"anchor": "Sealed baseline"}])
            place = output / "priority/calibration"
            write(place / "prepared.tsv", prepared(campaign.PRIORITY))
            write(output / "baseline_replay.tsv", [{"status": "Verified"}])
            context = (Path("source"), Path("archive"), Path("stage3"), prior, None, None, [])
            with (patch.object(campaign, "preflight"), patch.object(campaign, "sides", return_value=[]),
                  patch.object(campaign, "candidate_generators", return_value={}), patch.object(campaign, "check_seeds"),
                  patch.object(campaign, "schedule", side_effect=["1001", "1002", "1003"]) as submit):
                campaign.prepare_calibration(Path("root"), output, "priority", context)
            self.assertEqual([call.args[2:] for call in submit.call_args_list],
                             [("priority", "calibration", "pair"), ("remaining", "calibration", "prepare"),
                              ("priority", "calibration", "collect")])
            self.assertEqual(submit.call_args_list[2].kwargs, {"dependency": "afterany:1001"})
            self.assertEqual(len(read(place / "array_task_manifest.tsv")), 12799)

    def test_midpoint_windows_and_duplicate_avoidance(self):
        self.assertIsNone(campaign.midpoint_choice(direction(0.1, 0.17), [], 0.04))
        self.assertAlmostEqual(campaign.midpoint_choice(direction(0.1, 0.17), [], 0.08), 0.135)
        midpoint = campaign.midpoint_choice(direction(0.1, 0.13), [point(0.115)], 0.04)
        self.assertNotAlmostEqual(midpoint, 0.115)
        self.assertTrue(0.11 <= midpoint <= 0.12)
        self.assertIsNone(campaign.midpoint_choice(direction(0.1, 0.14), [point(0.12)], 0.04))
        self.assertIsNone(campaign.midpoint_choice(direction(0.1, 0.12), [], 0.04))

    def test_farther_retention_is_flagged_in_both_directions(self):
        for sign, side in [(1, "Upper"), (-1, "Lower")]:
            first = 0.5 + sign * 0.1
            second = 0.5 + sign * 0.2
            row = direction(0.5, first, side)
            rows = [point(first, "Excluded", "Near"), point(second, "Retained", "Far")]
            conflict, = campaign.order_conflicts(row, rows)
            self.assertEqual((conflict["earlier_excluded"], conflict["later_retained"]), ("Near", "Far"))
            self.assertEqual((conflict["requested_model"], conflict["requested_reasoning"]), ("Astra", "xhigh"))
            rows = [point(first, "Retained", "Near"), point(second, "Excluded", "Far")]
            self.assertFalse(campaign.order_conflicts(row, rows))

    def test_conflict_withholds_a_valid_midpoint_reserve(self):
        with TemporaryDirectory() as tmp:
            output = Path(tmp)
            row = direction(0.12, 0.15)
            points = [point(0.15, "Excluded", "Near"), point(0.17, "Retained", "Far")]
            with patch.object(campaign, "schedule") as submit:
                campaign.release_midpoint(Path("root"), output, "mu_reserve_1", {("mu_hp", "Upper"): row}, points)
            submit.assert_not_called()
            evidence, = read(output / "mu_reserve_1/adjudication_required.tsv")
            self.assertEqual(evidence["later_retained"], "Far")

    def test_seed_collision_against_last_confirmation_is_rejected(self):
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

    def test_p_reserve_frozen_archive_and_count_gate(self):
        prior = Path("results") / campaign.PREVIOUS
        self.assertEqual(campaign.p_archive(prior).parts[1], campaign.EXPLORATION)
        row = {"disposition": "Nonexceedance"}
        self.assertEqual(campaign.p_audit_gate([row] * 24, ineligible=4), (65, 4, True))
        self.assertEqual(campaign.p_audit_gate([row] * 23, ineligible=5), (65, 5, False))


if __name__ == "__main__":
    unittest.main()

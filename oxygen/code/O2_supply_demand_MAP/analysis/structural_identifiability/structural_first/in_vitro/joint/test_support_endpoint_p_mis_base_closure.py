"""Validate final p_mis_base closure scheduling without fitting or Slurm."""

import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from records import digest, read, write
import support_endpoint_p_mis_base_closure as campaign
from support_endpoint_two_confirmation import array_slots, assignment


def coordinate(value):
    return math.log(value / 1e-6) / math.log(5000)


def direction(status="Unresolved"):
    return dict(parameter="p_mis_base", side="Lower", status=status, retained_coordinate=8 / 9,
                excluded_coordinate=70 / 81, width=2 / 81, estimate_coordinate=1)


class FinalClosureTests(unittest.TestCase):
    def test_each_registered_outcome_closes_either_flank(self):
        point = direction()
        for group, (_, fixed, _) in campaign.STAGES.items():
            with self.subTest(group=group):
                coord = coordinate(fixed)
                self.assertTrue(campaign.closure_geometry(point, coord))
                widths = (point["retained_coordinate"] - coord, coord - point["excluded_coordinate"])
                self.assertAlmostEqual(max(widths), 8 / 405)
                self.assertAlmostEqual(min(widths), 2 / 405)
        self.assertFalse(campaign.closure_geometry(point, point["retained_coordinate"] - 0.001))

    def test_reserve_only_after_an_unresolved_primary_and_no_anomaly(self):
        for decision in ("Retained", "Excluded"):
            self.assertTrue(campaign.reserve_stop(dict(decision=decision), direction("Statistical endpoint bracket"), []))
            self.assertIn("Astra xhigh", campaign.reserve_stop(dict(decision=decision), direction(), []))
        for decision in campaign.RESERVE_DECISIONS:
            self.assertFalse(campaign.reserve_stop(dict(decision=decision), direction(), []))
            self.assertIn("Astra xhigh", campaign.reserve_stop(dict(decision=decision), direction(), [object()]))
        with self.assertRaises(ValueError):
            campaign.reserve_stop(dict(decision="Missing result"), direction(), [])

    def test_fixed_pair_counts_and_compact_binding_at_reserve_ceiling(self):
        self.assertEqual([x[2] for x in campaign.STAGES.values()], [25599, 51199])
        self.assertEqual(sum(x[2] for x in campaign.STAGES.values()), campaign.MAX_PAIRS)
        anchor, _, total = campaign.STAGES["reserve"]
        prepared = [dict(anchor=anchor, status="Ready", denominator=total)]
        manifest = campaign.make_manifest(prepared)
        self.assertEqual(len(manifest), 51199)
        self.assertEqual(manifest[-1], dict(task_id=51199, anchor=anchor, replicate=51199))
        self.assertEqual(assignment(array_slots(prepared), 51199), (prepared[0], 51199))
        with self.assertRaises(ValueError):
            assignment(array_slots(prepared), 51200)

    def test_seed_audit_includes_both_recent_campaigns(self):
        for name in (campaign.PREVIOUS, campaign.FOUR):
            with self.subTest(prior=name), TemporaryDirectory() as tmp:
                output = Path(tmp) / "current"
                prior = output.parent / campaign.PREVIOUS
                path = "primary/calibration/work/p/anchors/p/seeds.tsv"
                for run in (output.parent / name, output):
                    seeds = run / path
                    write(seeds, [{"replicate": 1, "entropy": "101 102 103 104 1"}])
                    write(seeds.with_name("design.tsv"), [{"seed_hash": digest(seeds)}])
                with self.assertRaisesRegex(ValueError, "Seed audit failed"):
                    campaign.check_seeds(output, prior)

    def test_scheduler_receipt_prevents_duplicate_submission(self):
        with TemporaryDirectory() as tmp:
            output = Path(tmp)
            receipt = output / "reserve/calibration/pair_job.tsv"
            def accept(*args, **kwargs):
                write(receipt, [dict(job_id="101", tasks=51199, dependency="")])
                return "101"
            with patch.object(campaign, "submit", side_effect=accept) as mocked:
                for _ in range(2):
                    self.assertEqual(campaign.schedule(Path("root"), output, "reserve", "calibration", "pair",
                                                       tasks=51199), "101")
                mocked.assert_called_once()
                self.assertEqual(mocked.call_args.kwargs["job_prefix"], "v7-pbase-final")
                with self.assertRaises(ValueError):
                    campaign.schedule(Path("root"), output, "reserve", "calibration", "pair", tasks=51198)

    def test_uncertain_scheduler_response_blocks_automatic_duplicate(self):
        with TemporaryDirectory() as tmp, patch.object(campaign, "submit", side_effect=OSError) as mocked:
            output = Path(tmp)
            with self.assertRaises(OSError):
                campaign.schedule(Path("root"), output, "primary", "calibration", "pair", tasks=25599)
            with self.assertRaisesRegex(RuntimeError, "Reconcile Slurm"):
                campaign.schedule(Path("root"), output, "primary", "calibration", "pair", tasks=25599)
            mocked.assert_called_once()

    def test_recovery_is_a_separate_frozen_array_then_collect(self):
        with TemporaryDirectory() as tmp:
            output = Path(tmp)
            place = output / "primary/calibration"
            prior = output / "prior"
            anchor = campaign.STAGES["primary"][0]
            write(place / "prepared.tsv", [dict(anchor=anchor, status="Ready")])
            write(prior / "tested_values.tsv", [dict(anchor="Prior")])
            pending = [dict(anchor=anchor, replicate=14, dataset_hash="sample_hash", pair_hash="pair_hash",
                            failed_arms="restricted")]
            info = (None, None, None, prior, None, None, [])
            with (patch.object(campaign, "collect_pairs", return_value=({"decision": "Inconclusive"}, [], "")),
                  patch.object(campaign, "recoverable", return_value=pending),
                  patch.object(campaign, "finalize") as finalize,
                  patch.object(campaign, "schedule", return_value="101") as schedule):
                campaign.collect_calibration(Path("root"), output, "primary", info)
            self.assertEqual([call.args[2:] for call in schedule.call_args_list],
                             [("primary", "recovery", "pair"), ("primary", "recovery", "finalize")])
            self.assertEqual(schedule.call_args_list[1].kwargs, {"dependency": "afterany:101"})
            self.assertEqual(read(output / "primary/recovery/array_task_manifest.tsv")[0]["dataset_hash"], "sample_hash")
            finalize.assert_not_called()


if __name__ == "__main__":
    unittest.main()

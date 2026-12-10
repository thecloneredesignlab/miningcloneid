"""Check campaign scheduling, reserve gates and frozen recovery without fitting."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from records import digest, read, write
import support_endpoint_two_confirmation as campaign


def direction(lo, hi):
    return dict(parameter=campaign.K[0], side=campaign.K[1], status="Unresolved",
                retained_coordinate=lo, excluded_coordinate=hi, width=hi - lo, estimate_coordinate=0.0)


def preparation(spec, ready=True):
    return dict(anchor=spec[0], parameter=spec[1], side=spec[2], status="Ready" if ready else "Observed fit unresolved",
                denominator=spec[4])


class TwoDirectionTests(unittest.TestCase):
    def test_plan_and_interleaved_main(self):
        campaign.check_plan()
        rows = [preparation(spec) for spec in campaign.MAIN]
        manifest = campaign.make_manifest(rows)
        self.assertEqual(len(manifest), 51197)
        self.assertEqual(campaign.MAX_PAIRS, 127991)
        self.assertEqual([row["anchor"] for row in manifest[:4]],
                         [rows[0]["anchor"], rows[1]["anchor"], rows[2]["anchor"], rows[0]["anchor"]])
        self.assertEqual([row["replicate"] for row in manifest[:8]], [1, 1, 1, 2, 3, 2, 2, 4])
        self.assertEqual(len({(row["anchor"], row["replicate"]) for row in manifest}), 51197)
        self.assertEqual(manifest[-1]["replicate"], 25599)

    def test_generation_failure_allows_other_qualified_main_anchors(self):
        rows = [preparation(spec, i != 1) for i, spec in enumerate(campaign.MAIN)]
        manifest = campaign.make_manifest(rows)
        self.assertEqual(len(manifest), 38398)
        self.assertFalse(any(row["anchor"] == rows[1]["anchor"] for row in manifest))

    def test_k_release_uses_archived_decision(self):
        self.assertEqual(campaign.reserve_mode(campaign.K, "k_first", direction(.1, .125),
                                               [{"decision": "Retained"}]), "Closure")
        self.assertEqual(campaign.reserve_mode(campaign.K, "k_first", direction(.1, .155),
                                               [{"decision": "Inconclusive"}]), "Trisections")
        self.assertEqual(campaign.reserve_mode(campaign.K, "k_first", direction(.1, .155),
                                               [{"decision": "Observed fit unresolved"}]), "Stop")

    def test_p_release_requires_new_decisive_evidence(self):
        self.assertEqual(campaign.reserve_mode(campaign.P, "p_first", direction(.2, .27),
                                               [{"decision": "Inconclusive"}] * 2), "Stop")
        self.assertEqual(campaign.reserve_mode(campaign.P, "p_first", direction(.2, .27),
                                               [{"decision": "Inconclusive"}, {"decision": "Retained"}]), "Trisections")
        self.assertEqual(campaign.reserve_mode(campaign.P, "p_first", direction(.2, .235),
                                               [{"decision": "Observed fit unresolved"}, {"decision": "Excluded"}]), "Closure")
        self.assertEqual(campaign.reserve_mode(campaign.P, "p_first", direction(.2, .219),
                                               [{"decision": "Excluded"}]), "Stop")

    def test_terminal_reserve_needs_a_narrower_bracket(self):
        mode = {"mode": "Trisections", "previous_width": .05}
        for target, group in [(campaign.K, "k_closure"), (campaign.P, "p_closure")]:
            self.assertEqual(campaign.reserve_mode(target, group, direction(.1, .13), [], mode), "Closure")
            self.assertEqual(campaign.reserve_mode(target, group, direction(.1, .145), [], mode), "Stop")
            self.assertEqual(campaign.reserve_mode(target, group, direction(.1, .11), [], mode), "Stop")
            self.assertEqual(campaign.reserve_mode(target, group, direction(.1, .13), [],
                                                   dict(mode, previous_width=.03)), "Stop")
            self.assertEqual(campaign.reserve_mode(target, group, direction(.1, .13), [],
                                                   dict(mode, mode="Closure")), "Stop")

    def test_prior_seed_collision_is_rejected(self):
        with TemporaryDirectory() as tmp:
            output = Path(tmp) / "current"
            prior = output.parent / campaign.PREVIOUS
            path = "main/calibration/work/k/anchors/k/seeds.tsv"
            for run in (prior, output):
                seeds = run / path
                write(seeds, [{"replicate": 1, "entropy": "101 102 103 104 1"}])
                write(seeds.with_name("design.tsv"), [{"seed_hash": digest(seeds)}])
            with self.assertRaisesRegex(ValueError, "Seed audit failed"):
                campaign.check_seeds(output, prior)

    def test_recovery_launches_separate_dependency_bound_array(self):
        with TemporaryDirectory() as tmp:
            output = Path(tmp)
            prior = output / "prior"
            place = output / "main/calibration"
            row = preparation(campaign.MAIN[0])
            write(place / "prepared.tsv", [row])
            write(prior / "tested_values.tsv", [{"anchor": "sealed"}])
            eligible = dict(anchor=row["anchor"], replicate=15, dataset_hash="sample", pair_hash="pair",
                            failed_arms="restricted")
            ctx = (None, None, None, prior, None, None, [])
            with (patch.object(campaign, "collect_pairs", return_value=({"decision": "Inconclusive"}, [], "")),
                  patch.object(campaign, "recoverable", return_value=[eligible]),
                  patch.object(campaign, "finalize") as finalize,
                  patch.object(campaign, "schedule", return_value="1001") as schedule):
                campaign.collect_calibration(Path("root"), output, "main", ctx)
            self.assertEqual([call.args[2:] for call in schedule.call_args_list],
                             [("main", "recovery", "pair"), ("main", "recovery", "finalize")])
            self.assertEqual(schedule.call_args_list[1].kwargs, {"dependency": "afterany:1001"})
            finalize.assert_not_called()
            manifest, = read(output / "main/recovery/array_task_manifest.tsv")
            self.assertEqual(manifest["dataset_hash"], "sample")

    def test_recovery_avoids_futile_or_decisive_cases(self):
        self.assertEqual(campaign.recoverable(Path("unused"),
                         dict(processed=199, unresolved=10, unrun=0, decision="Excluded")), [])
        self.assertEqual(campaign.recoverable(Path("unused"),
                         dict(processed=198, unresolved=10, unrun=1, decision="Inconclusive")), [])
        with TemporaryDirectory() as tmp:
            anchor = Path(tmp)
            write(anchor / "design.tsv", [{"observed_rise": 0.5}])
            draws = [dict(replicate=i, status="unresolved" if i == 199 else "verified", statistic=0.5,
                          nested="True", restricted_reproduced="False", unrestricted_reproduced="True", cpu_seconds=0)
                     for i in range(1, 200)]
            with patch.object(campaign, "outcomes", return_value=draws), patch.object(campaign, "still_possible",
                                                                                     return_value=False) as gate:
                self.assertEqual(campaign.recoverable(anchor, dict(processed=199, unresolved=1, unrun=0,
                                                                   decision="Inconclusive")), [])
            self.assertEqual(gate.call_args.args[3], {199})


if __name__ == "__main__":
    unittest.main()

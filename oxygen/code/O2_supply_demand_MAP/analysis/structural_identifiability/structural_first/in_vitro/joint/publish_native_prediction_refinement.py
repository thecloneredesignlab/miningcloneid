"""Publish the independently replayed seed144 endpoint brackets and V7 comparison."""

import argparse
from collections import Counter
from pathlib import Path

from native_prediction_ranges import build, PREDICTION, SUPPLY
from native_prediction_refinement import LIMITS, day_records, peaks
from records import read, write


def keyed(rows):
    out = {(r["parameter"], r["side"]): r for r in rows}
    assert len(out) == len(rows)
    return out


def endpoints(study, selected, main):
    replays = study / "production/endpoint_replay"
    maximum_changes = peaks(replays)
    day_rows = day_records(replays)
    audit = {r["point_id"]: r for r in read(study / "endpoint_replay_audit.tsv")}
    raw = {r["point_id"]: r for r in read(replays / "scores.tsv")}
    aliases = dict(growth="Growth", karyotype="Karyotype", flow="Flow")
    rows, switches = [], []
    for key, saved in selected.items():
        row = main[key]
        a, b = row["inside_point"], row["outside_point"]
        assert a == saved["inside_point"] and b == saved["outside_point"]
        assert all(audit[q]["passed"] == "True" for q in (a, b))
        assert row["readouts"] == saved["first_failing_readouts"]
        assert raw[b]["status"] == saved["first_failing_status"]
        assert row["limit"] in (PREDICTION, SUPPLY)
        labels = [k for k, tol in LIMITS.items() if b in maximum_changes and maximum_changes[b][k][0] > tol]
        assert ",".join(labels) == row["readouts"]
        assert all(maximum_changes[a][k][0] <= tol for k, tol in LIMITS.items())
        if b in day_rows:
            for former, latter in zip(day_rows[a], day_rows[b], strict=True):
                segment, obs, prop, _ = former
                other, next_obs, next_prop, _ = latter
                assert segment == other
                if (obs, prop) != (next_obs, next_prop):
                    switches.append(dict(parameter=key[0], side=key[1], segment=segment,
                                         passing_observation_day=obs, failing_observation_day=next_obs,
                                         passing_propagation_day=prop, failing_propagation_day=next_prop))
        term = " + ".join(aliases[k] for k in labels) or "Donor supply"
        metrics = {}
        for readout, tol in LIMITS.items():
            metrics[f"{readout}_tolerance"] = tol
            for label, q in (("inside", a), ("outside", b)):
                change, sample = maximum_changes[q].get(readout, ("", ""))
                metrics.update({f"{readout}_{label}_change": change, f"{readout}_{label}_sample": sample})
        rows.append(dict(row, archived_inside=saved["archived_inside"], archived_outside=saved["archived_outside"],
                         first_limit_description=term, readout_order=saved["precedence"],
                         passing_total=raw[a]["total"], failing_total=raw[b]["total"],
                         passing_minimum_supply_ratio=(1 + float(raw[a]["donor_margin"])),
                         failing_minimum_supply_ratio=(1 + float(raw[b]["donor_margin"])),
                         both_endpoints_replayed=True, technical_block=saved["technical_block"], **metrics))
    assert len(rows) == 21
    write(study / "refined_endpoints.tsv", rows)
    fields = tuple("parameter side segment passing_observation_day failing_observation_day "
                   "passing_propagation_day failing_propagation_day".split())
    if switches:
        write(study / "refined_bracket_day_switches.tsv", switches)
    else:
        (study / "refined_bracket_day_switches.tsv").write_text("\t".join(fields) + "\n")
    return rows


def describe(row):
    labels = row["readouts"].split(",") if row["readouts"] else []
    if row["limit"] == PREDICTION:
        return " + ".join(x.capitalize() for x in labels)
    return {"Starts at domain boundary": "At bound", "Domain boundary": "To bound",
            SUPPLY: "Donor supply"}.get(row["limit"], row["limit"])


def publish(study, native, v7, previous):
    build(native, v7, study, supplement=study)
    final = read(study / "directional_ranges.tsv")
    old = read(previous / "directional_ranges.tsv")
    assert [r for r in final if r["environment"] == "v7"] == [r for r in old if r["environment"] == "v7"]
    by_v7 = keyed([r for r in final if r["environment"] == "v7"])
    by_seed = keyed([r for r in final if r["environment"] == "seed144"])
    before = keyed([r for r in old if r["environment"] == "seed144"])
    selected = keyed(read(study / "solver_endpoints.tsv"))
    assert all(row == before[key] for key, row in by_seed.items() if key not in selected)
    refined = endpoints(study, selected, by_seed)
    unresolved = [r for r in refined if r["readout_order"] != "Single readout at first failing probe"]
    co_switch = [r for r in refined if r["observation_day_switches"] or r["propagation_day_switches"]]
    reentry = [r for r in by_seed.values() if r["reentry_value"]]
    max_width = max(float(r["bracket_width"]) for r in refined)
    totals = Counter(describe(r) for r in by_seed.values())
    accounting = read(study / "forward_accounting.tsv")
    count = sum(int(r["calls"]) for r in accounting)
    preflight, = read(study / "preflight_gate.tsv")
    width_count = sum(float(r["bracket_width"]) <= 0.001 + 1e-12 for r in refined)
    names = list(dict.fromkeys(name for name, side in by_seed))
    s = [
        "# Refined prediction-tolerance ranges in the seed144 and V7 native environments", "",
        f"The production SIF preflight reproduced the seed144 objective ({float(preflight['production_objective']):.15f}), "
        "predictions, and selected days. Two baseline evaluations and two archived perturbations passed. "
        f"The refinement completed {width_count} of 21 main brackets to a width of at most 0.001 in production coordinates "
        f"(largest width {max_width:.6g}). An independent production SIF process reproduced all 42 bracket probes. "
        f"The run used {count} new forward evaluations out of 200. All 28 V7 directional range records reproduced exactly "
        "from the existing V7 archive.", "",
        "The seed144 scan varied one mechanism at a time and fixed the rest of the archived vector. "
        "The production scorer continues to select observation and propagation days under perturbation. "
        "The limits are log(1.05) per day for the maximum absolute log-growth change across 114 passages, and 0.05 total "
        "variation for each of 12 karyotype and 20 flow sample distributions. "
        "The half and double growth tolerance checks reuse the full augmented grid. Their widths reflect the available "
        "probes because targeted refinement and replay apply to the main tolerance.", "",
        "A solid range ends at the last tested passing point before the first tested failure. Each refined endpoint is "
        "bracketed by that point and the first failing probe. Multiple readouts listed together exceeded tolerance in "
        "the same failing probe. A co-bracketed day switch is reported when endpoint signatures differ. "
        "Its exact position relative to the prediction crossing remains unresolved within that bracket.", "",
        "## Main paired ranges", "",
        "| Mechanism | V7 passing range | V7 lower / upper limit | Seed144 passing range | Seed144 lower / upper limit |",
        "|---|---:|---|---:|---|",
    ]
    for name in names:
        cells = []
        for env in (by_v7, by_seed):
            lo, hi = (env[name, side] for side in ("Lower", "Upper"))
            cells.extend([f"{float(lo['inside']):.8g} to {float(hi['inside']):.8g}",
                          " / ".join(describe(r) for r in (lo, hi))])
        s.append(f"| `{name}` | {' | '.join(cells)} |")
    s.extend(["", "## Endpoint attribution", "",
              "| First sampled limit | Seed144 directions |",
              "|---|---:|"])
    s.extend(f"| {label} | {n} |" for label, n in sorted(totals.items()))
    s.append("")
    for label, rows in (("Unresolved readout or supply order", unresolved),
                        ("Day switch in the same bracket", co_switch),
                        ("Sampled reentry beyond the first failure", reentry)):
        items = [f"`{r['parameter']}` {r['side'].lower()}" for r in rows]
        s.append(f"- {label} ({len(items)})" + (f" includes {', '.join(items)}." if items else "."))
    s.extend(["", "The ranges are conditional on their reference vectors, native observation rules, and prediction "
              "tolerances. Endpoints at parameter-domain boundaries describe the scanned domain. "
              "Readout precedence describes this fixed-vector perturbation experiment.", "",
              "## Forward evaluations", "", "| Stage | Calls | Allocation |",
              "|---|---:|---:|"])
    s.extend(f"| {r['stage']} | {r['calls']} | {r['cap']} |" for r in accounting)
    s.extend(["", "## Evidence", "",
              "- [Paired prediction-tolerance PDF](native_prediction_tolerance_ranges_refined.pdf)",
              "- [Main ranges for all 14 mechanisms](parameter_ranges.tsv) and [56 directional records](directional_ranges.tsv)",
              "- [21 refined endpoints and readout-specific values](refined_endpoints.tsv)",
              "- [Observation and propagation day transitions](refined_bracket_day_switches.tsv)",
              "- [Half and double growth tolerance checks](seed144_growth_tolerance_checks.tsv)",
              "- [Production preflight audit](endpoint_preflight_audit.tsv) and [42 independent endpoint replays](endpoint_replay_audit.tsv)",
              "- [Forward evaluation accounting](forward_accounting.tsv)", ""])
    (study / "REPORT.md").write_text("\n".join(s))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("study", "native", "v7", "previous"):
        parser.add_argument(argument, type=Path)
    publish(**vars(parser.parse_args()))

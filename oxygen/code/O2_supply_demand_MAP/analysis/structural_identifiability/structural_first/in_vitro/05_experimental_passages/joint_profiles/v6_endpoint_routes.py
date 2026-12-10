"""Execute the registered follow-up routes for seven unresolved V6 directions."""

import argparse
from html import escape
from pathlib import Path
from shutil import copyfile

from scipy.stats import binom

import calibrate_bootstrap as batch
from scan import ARCHIVES, Run, digest, read, write
from v6_closure_confirmation import union_rows
from v6_confirm_endpoints import point_key
from v6_endpoint_route_fresh import OUT, SEALED, collect, freeze, run_pair, stage_dir, stage_tasks
from v6_endpoint_route_recovery import stage_dir as recovery_dir
from v6_pair_array import locked
from v6_panel import plot
from v6_precision_followup import OUT as PRECISION, audit_observed, utc
from v6_precision_pairs import bounds, decision
from v6_seven_fresh import preflight
from v6_sides import SOURCE, inventory


PREVIOUS = SEALED
RAW = ARCHIVES / "20261204_v6_remaining_confirmation_01"
TARGETED = ARCHIVES / "20261204_v6_targeted_confirmation_01"
SCREEN = {
    11: ("p_mis_base", "Lower", .83, "Retained"),
    12: ("p_wgd", "Upper", .98, "Retained"),
    13: ("buffer_smax", "Upper", .87, "Retained"),
    14: ("gamma_mu", "Upper", .96, "Excluded"),
    15: ("gamma_mu", "Upper", .95, "Retained"),
}
CONFIRM = {
    **{n + 10: spec for n, spec in SCREEN.items()},
    26: ("p_wgd", "Upper", .99, "Excluded"),
    27: ("buffer_smax", "Upper", .89, "Excluded"),
    28: ("k_o_mis", "Upper", .23, "Retained"),
    29: ("mu_hp", "Upper", .24, "Excluded"),
}
REPAIR = (
    ("p_mis_base", .81, "a81_p_mis_base_lower", PREVIOUS, "recovery_precision.tsv", 1, 1),
    ("k_o_mis", .25, "a211_k_o_mis_upper", PREVIOUS, "precision_audit.tsv", 1, 19),
    ("mu_hp", .24, "a41_mu_hp_upper", PREVIOUS, "recovery_precision.tsv", 1, 1),
    ("n_O", .40, "a12_n_O_lower", TARGETED, "precision_audit.tsv", 2, 22),
    ("k_o_mis", .23, "a11_k_o_mis_upper", PRECISION, "precision_audit.tsv", 3, 17),
    ("buffer_smax", .89, "a14_buffer_smax_upper", PRECISION, "precision_audit.tsv", 4, 21),
)
SIZES = (3200, 4600, 6400, 9600, 12800, 16000)
SCREEN_CAP = 3000
CONFIRM_CAP = 16000


def row_for(directory, table, label):
    row, = (row for row in read(directory / table) if row["anchor"] == label)
    return row


def source_point(name, coordinate):
    row, = (r for r in read(PREVIOUS / "tested_values.tsv") if r["parameter"] == name
            and abs(float(r["coordinate"]) - coordinate) < 1e-12)
    return row


def repaired(original, rows, quality):
    assert len({r["seed"] for r in rows}) == len(rows)
    observed = float(original["observed_statistic"])
    assert all(r["old_status"] == "unresolved" and r["new_status"] in ("verified", "unresolved") for r in rows)
    output = dict(original, repaired_pairs=len(rows), quality_pass=quality)
    decisions = []
    for group, alpha in (("pooled", .05), ("fresh", .025)):
        selected = [float(r["statistic"]) for r in rows if r["new_status"] == "verified"
                    and (group == "pooled" or r["block"] == "Fresh")]
        total, good, unknown, unrun, exceed = (int(original[group + "_" + key]) for key in
                                               ("total", "verified", "unresolved", "unrun", "exceedances"))
        found = sum(value >= observed for value in selected)
        assert all(value >= 0 and value < float("inf") for value in selected)
        assert len(selected) <= unknown
        good, unknown, exceed = good+len(selected), unknown-len(selected), exceed+found
        assert total == good + unknown + unrun
        interval = bounds(total, exceed, unknown+unrun, alpha)
        verdict = decision(interval)
        decisions.append(verdict)
        output.update({group + "_" + key: value for key, value in interval.items()})
        output.update({group + "_" + key: value for key, value in
                       dict(verified=good, unresolved=unknown, exceedances=exceed, decision=verdict,
                            recovered=len(selected), recovered_exceedances=found).items()})
    output["decision"] = decisions[0] if decisions[0] == decisions[1] and quality == "True" else "Inconclusive"
    return output


def evidence():
    recovery = {}
    for name, coordinate, label, archive, table, stage, count in REPAIR:
        folder = recovery_dir(stage)
        if (folder / "COLLECT.sha256").is_file():
            batch.check_seal(folder / "COLLECT.sha256")
            charge, = read(folder / "accounting.tsv")
            rows = [r for r in read(folder / "recovery_results.tsv") if r["source_anchor"] == label]
            assert len(rows) == count
            source = row_for(archive, table, label)
            assert source["parameter"] == name and abs(float(source["coordinate"])-coordinate) < 1e-12
            recovery[name, coordinate] = repaired(source, rows, charge["quality_pass"])
    fresh = {}
    for number in (*SCREEN, *CONFIRM):
        folder = stage_dir(number)
        if (folder / "COLLECT.sha256").is_file():
            batch.check_seal(folder / "COLLECT.sha256")
            charge, = read(folder / "accounting.tsv")
            row, = read(folder / "anchor_results.tsv")
            assert row["phase"] == ("Screening" if number in SCREEN else "Confirmation")
            quality = charge["quality_pass"]
            fresh[number] = dict(row, quality_pass=quality, numerical_decision=row["decision"],
                                 decision=row["decision"] if quality == "True" else "Inconclusive")
    return recovery, fresh


def count_threshold(n, alpha, retain):
    """Strict simultaneous add-one and Clopper–Pearson condition."""
    if retain:
        k = int(binom.isf(alpha / 2, n, .05)) + 1
        while binom.sf(k - 1, n, .05) >= alpha/2 or (k+1)/(n+1) <= .05:
            k += 1
    else:
        k = int(binom.ppf(alpha / 2, n, .05)) - 1
        while binom.cdf(k, n, .05) >= alpha/2 or (k+1)/(n+1) >= .05:
            k -= 1
    return k


def design(row, target, from_screen=False):
    """Conservative exact probability for both gates, using the same new count."""
    if row is None or row.get("quality_pass", "True") != "True":
        return dict(needed=0, planning_rate="", power="", stressed_power="")
    retain = target == "Retained"
    n, k, uncertain = (int(row["pooled_" + key]) for key in ("total", "exceedances", "unresolved"))
    uncertain += int(row["pooled_unrun"])
    m, j, unclear = (int(row["fresh_" + key]) for key in ("total", "exceedances", "unresolved"))
    unclear += int(row["fresh_unrun"])
    rate = (j if retain else j + unclear)/m
    if from_screen:
        second = (k if retain else k + uncertain)/n
        rate = min(rate, second) if retain else max(rate, second)
        n, k, uncertain = n-m, k-j, uncertain-unclear
    assert 0 <= rate <= 1 and 0 <= k <= k+uncertain <= n
    stress = max(0, rate-.0025) if retain else min(1, rate+.0025)
    for size in SIZES:
        pool = count_threshold(n+size, .05, retain)
        independent = count_threshold(size, .025, retain)
        if retain:
            cutoff = max(independent, pool-k)
            p, q = (float(binom.sf(cutoff-1, size, r)) for r in (rate, stress))
        else:
            cutoff = min(independent, pool-k-uncertain)
            p, q = (float(binom.cdf(cutoff, size, r)) for r in (rate, stress))
        if p >= .8 and q >= .5:
            return dict(needed=size, planning_rate=rate, power=p, stressed_power=q, audited_size=size,
                        count_threshold=cutoff)
    return dict(needed=0, planning_rate=rate, power=p, stressed_power=q, audited_size=size, count_threshold=cutoff)


def snapshot(run, recovery, fresh):
    old_side = {(r["parameter"], r["side"]): r for r in read(PREVIOUS / "endpoint_status.tsv")}
    directions = {key for key, row in old_side.items() if row["status"] == "Unresolved"}
    points = {point_key(r): r for r in read(PREVIOUS / "tested_values.tsv")}
    for row in (*recovery.values(), *(fresh[n] for n in CONFIRM if n in fresh)):
        key = point_key(row)
        assert key in points
        candidate = row["decision"]
        points[key] = dict(points[key], decision=candidate, source="Archived recovery or independent confirmation",
                           reason=(f'{row["pooled_decision"]} pooled, {row["fresh_decision"]} independent; '
                                   f'quality pass {row["quality_pass"]}'))
    sides = {(r["parameter"], r["side"]): r for r in inventory(run, points.values())}
    for key, row in sides.items():
        assert float(row["domain_bound"]) == float(old_side[key]["domain_bound"])
        if key not in directions:
            assert row["status"] == old_side[key]["status"]
        elif row["possible_reentry"]:
            row.update(status="Unresolved", stop_reason="Sampled re-entry requires a support-component audit")
    return points, sides, directions


def registered_designs(recovery, fresh):
    planned = {n+10: design(fresh.get(n), SCREEN[n][3], from_screen=True) for n in SCREEN}
    history, = (r for r in read(PREVIOUS / "recovery_precision.tsv")
                if r["parameter"] == "p_wgd" and abs(float(r["coordinate"])-.99) < 1e-12)
    planned.update({
        26: design(history, "Excluded"),
        27: design(recovery.get(("buffer_smax", .89)), "Excluded"),
        28: design(recovery.get(("k_o_mis", .23)), "Retained"),
        29: design(recovery.get(("mu_hp", .24)), "Excluded"),
    })
    return planned


def spent(phase):
    count = 0
    for number in (SCREEN if phase == "Screening" else CONFIRM):
        folder = stage_dir(number)
        intents = read(folder / "submission_intent.tsv")
        if intents:
            intent, = intents
            count += int(intent["tasks"])
    return count


def decisions(recovery, fresh, sides):
    planned = registered_designs(recovery, fresh)
    screen_left, confirm_left = SCREEN_CAP-spent("Screening"), CONFIRM_CAP-spent("Confirmation")
    assert min(screen_left, confirm_left) >= 0
    priority_done = all(key in recovery for key in (("p_mis_base", .81), ("k_o_mis", .25), ("mu_hp", .24)))
    p_base = recovery.get(("p_mis_base", .81), {})
    mu = recovery.get(("mu_hp", .24), {})
    k_o = recovery.get(("k_o_mis", .25), {})
    gate = []
    for number, (name, side, x, goal) in {**SCREEN, **CONFIRM}.items():
        phase = "Screening" if number in SCREEN else "Confirmation"
        want = 600 if phase == "Screening" else planned[number]["needed"]
        row = dict(stage=number, parameter=name, side=side, coordinate=x, phase=phase, target=goal, release_pairs=0)
        if phase == "Confirmation":
            row.update(planned[number])
        if number in fresh:
            reason = ("Screening evidence collected" if phase == "Screening"
                      else f'Confirmation collected: {fresh[number]["decision"]}')
        elif (stage_dir(number) / "submission_intent.tsv").is_file():
            reason = "Submission recorded; awaiting sealed collection"
        elif not priority_done:
            reason = "Priority frozen-pair review is pending"
        elif sides[name, side]["possible_reentry"]:
            reason = "Sampled re-entry needs review"
        elif sides[name, side]["status"] != "Unresolved":
            reason = "Endpoint has reached the registered resolution"
        elif not want:
            reason = "No fixed block passes both power criteria or required evidence is pending"
        else:
            checks = {
                11: (p_base.get("decision") == "Excluded", "Archived .81 exclusion was not established"),
                15: (bool(planned[24]["needed"]) and planned[24]["needed"]+SIZES[0] <= confirm_left,
                     "The .96 screen leaves no viable two-anchor confirmation route"),
                21: (p_base.get("decision") == "Excluded", "Archived .81 exclusion was not established"),
                22: (bool(planned[26]["needed"]) and want+planned[26]["needed"] <= confirm_left,
                     "The two-anchor p_wgd route does not fit the remaining ceiling"),
                23: (bool(planned[27]["needed"]) and want+planned[27]["needed"] <= confirm_left,
                     "The two-anchor buffer_smax route does not fit the remaining ceiling"),
                24: (bool(planned[25]["needed"]) and want+planned[25]["needed"] <= confirm_left,
                     "The two-anchor gamma_mu route does not fit the remaining ceiling"),
                25: (fresh.get(24, {}).get("decision") == "Excluded", "Confirmation at .96 did not establish exclusion"),
                26: (fresh.get(22, {}).get("decision") == "Retained", "Confirmation at .98 did not establish retention"),
                27: (fresh.get(23, {}).get("decision") == "Retained", "Confirmation at .87 did not establish retention"),
                28: (k_o.get("decision") == "Excluded", "Archived .25 exclusion was not established"),
                29: (mu.get("fresh_recovered") == 1 and mu.get("fresh_recovered_exceedances") == 0,
                     "Frozen pair 731 did not verify as a non-exceedance"),
            }
            passes, failed = checks.get(number, (True, ""))
            if not passes:
                reason = failed
            elif want > (screen_left if phase == "Screening" else confirm_left):
                reason = "The fixed block exceeds the remaining draw ceiling"
            else:
                row["release_pairs"] = want
                reason = "Registered screen or independent confirmation gates passed"
        gate.append(dict(row, reason=reason))
    for number, name, condition, reason in (
        (2, "n_O", priority_done, "Audit .40; no confirmation within the current ceiling"),
        (3, "k_o_mis", k_o.get("decision") == "Excluded", "Recover .23 only after .25 exclusion"),
        (4, "buffer_smax", bool(planned[23]["needed"]) and planned[23]["needed"]+SIZES[0] <= confirm_left,
         "Recover .89 only after a viable retention screen at .87 and room for both anchors"),
    ):
        folder = recovery_dir(number)
        existing = (folder / "submission.tsv").is_file() or (folder / "COLLECT.sha256").is_file()
        gate.append(dict(stage=number, parameter=name, side="", coordinate="", phase="Archived recovery",
                         release_pairs=0, recovery_ready=bool(condition and not existing), reason=reason))
    return gate


def context(run):
    recovery, fresh = evidence()
    points, sides, directions = snapshot(run, recovery, fresh)
    return recovery, fresh, points, sides, directions, decisions(recovery, fresh, sides)


def confirmation_source(number):
    sources = {
        26: (RAW, "a13_p_wgd_upper", (PREVIOUS / "recovery/stage_02",)),
        27: (PRECISION, "a14_buffer_smax_upper", (recovery_dir(4),)),
        28: (PRECISION, "a11_k_o_mis_upper", (recovery_dir(3),)),
        29: (RAW, "a41_mu_hp_upper", (PREVIOUS / "recovery/stage_01", recovery_dir(1))),
    }
    if number in sources:
        archive, label, overlays = sources[number]
        return (archive, label, row_for(archive, "precision_audit.tsv", label)), overlays
    return None, ()


def dispatch(number):
    with locked(OUT / ".release.lock"):
        run = Run(SOURCE)
        preflight(run)
        batch.check_seal(PREVIOUS / "FINAL.sha256")
        _, fresh, _, _, _, gates = context(run)
        planned, = (row for row in gates if row["stage"] == number and row["phase"] != "Archived recovery")
        if not planned["release_pairs"]:
            raise RuntimeError(planned["reason"])
        if number in CONFIRM and any((stage_dir(k) / "submission_intent.tsv").is_file() and k not in fresh
                                    for k in CONFIRM):
            raise RuntimeError("Wait for the current confirmation block before allocating the next route")
        if number in (14, 15):
            for x in (.95, .96):
                point = source_point("gamma_mu", x)
                path = ARCHIVES / point["packet"]
                batch.check_seal(path / "FREEZE.sha256")
                audit_observed(path, run, "gamma_mu", float(point["value"]))
        folder = stage_dir(number)
        folder.mkdir(parents=True, exist_ok=True)
        write(folder / "release_gate.tsv", [planned])
        point = source_point(planned["parameter"], planned["coordinate"])
        historic, overlays = confirmation_source(number)
        fixed = freeze(run, point, planned["side"], number, planned["phase"], planned["release_pairs"],
                       archived=historic, overlays=overlays)
        print(stage_tasks(fixed), flush=True)


def report(run, terminal):
    final = OUT / "FINAL.sha256"
    if final.is_file():
        batch.check_seal(final)
        return
    recovery, fresh, points, sides, directions, gates = context(run)
    if terminal:
        assert all(not row.get("release_pairs") and not row.get("recovery_ready") for row in gates)
        assert all(not (stage_dir(n) / "submission_intent.tsv").exists() or n in fresh for n in (*SCREEN, *CONFIRM))
        for n in range(1, 5):
            assert not (recovery_dir(n) / "submission.tsv").exists() or (recovery_dir(n) / "COLLECT.sha256").exists()
    OUT.mkdir(parents=True, exist_ok=True)
    chosen = []
    for key in sorted(directions):
        row = sides[key]
        detail = " | ".join(f'{item["phase"]} {item["coordinate"]}: {item["reason"]}'
                            for item in gates if item["parameter"] == row["parameter"])
        chosen.append(dict(row, latest_evidence=detail))
    count = sum(row["status"] != "Unresolved" for row in chosen)
    tables = {
        "endpoint_status.tsv": list(sides.values()), "requested_endpoints.tsv": chosen,
        "tested_values.tsv": list(points.values()), "branch_decisions.tsv": union_rows(gates),
        "recovery_precision.tsv": union_rows(list(recovery.values())),
        "screening_audit.tsv": union_rows([fresh[n] for n in SCREEN if n in fresh]),
        "precision_audit.tsv": union_rows([fresh[n] for n in CONFIRM if n in fresh]),
    }
    for filename, rows in tables.items():
        if rows:
            write(OUT / filename, rows)
    copyfile(PREVIOUS / "domain_audit.tsv", OUT / "domain_audit.tsv")
    archived = [r for p in sorted((OUT / "recovery").glob("*/accounting.tsv")) for r in read(p)]
    new = [r for p in sorted((OUT / "stages").glob("*/accounting.tsv")) for r in read(p)]
    charge = archived + new
    write(OUT / "resources.tsv", [dict(
        archived_pairs=sum(int(r["tasks"]) for r in archived), archived_verified=sum(int(r["verified"]) for r in archived),
        archived_unresolved=sum(int(r["unresolved"]) for r in archived),
        archived_starts=sum(int(r["new_optimizer_starts"]) for r in archived),
        screening_pairs=sum(int(r["tasks"]) for r in new if r["phase"] == "Screening"),
        confirmation_pairs=sum(int(r["tasks"]) for r in new if r["phase"] == "Confirmation"),
        new_verified=sum(int(r["verified"]) for r in new), new_unresolved=sum(int(r["unresolved"]) for r in new),
        new_unrun=sum(int(r["unrun"]) for r in new),
        red_core_hours=sum(float(r["red_core_hours"]) for r in charge),
        red_failed_tasks=sum(int(r["red_task_nonzero_exits"]) for r in charge))])
    write(OUT / "progress.tsv", [dict(newly_confirmed=count, confirmed_of_original_17=10+count, still_unresolved=7-count,
              status="Closed" if terminal else "In progress", updated_utc=utc())])
    svg, _ = plot(list(sides.values()), list(points.values()), run.conf, OUT / "panel_a_data.tsv")
    (OUT / "endpoint_figure.svg").write_text(svg + "\n")
    columns = ("parameter", "side", "status", "supported", "excluded", "width", "latest_evidence")
    body = "".join("<tr>" + "".join(f"<td>{escape(str(row[key]))}</td>" for key in columns) + "</tr>"
                   for row in chosen)
    links = " · ".join(f'<a href="{name}">{name}</a>' for name in (*tables, "resources.tsv", "domain_audit.tsv",
                      "controller_accounting.tsv", "model_execution.tsv") if (OUT / name).is_file())
    (OUT / "REPORT.html").write_text(
        '<!doctype html><html lang="en"><head><meta charset="utf-8"><title>V6 endpoint routes</title>'
        '<style>body{font:16px system-ui;max-width:82rem;margin:2rem auto}table{border-collapse:collapse}'
        'td,th{border-bottom:1px solid #ccc;padding:.5rem;text-align:left}svg{max-width:100%}</style></head><body>'
        '<h1>Three-readout V6 endpoint confirmation</h1>'
        f'<p>{count} of seven directions met the registered criterion in this round. '
        f'{10+count} of the original 17 directions are confirmed. The model jointly scores corrected visible counts, '
        'death classifications and chromosome counts under strict donor inheritance.</p>'
        '<p>Screening data guide fixed-block allocation. They are excluded from the independently frozen final '
        'calibration and its historical pool. Both failure-inclusive tail assessments must agree on the same side '
        'of 0.05. The registered bracket width is 0.02.</p>'
        f'{svg}<table><tr><th>Parameter</th><th>Side</th><th>Status</th><th>Retained</th><th>Excluded</th>'
        f'<th>Scaled width</th><th>Gate evidence</th></tr>{body}</table><p>{links}</p></body></html>\n')
    if terminal:
        file_root = Path(__file__).resolve().parent
        names = ("v6_endpoint_routes.py", "v6_endpoint_route_recovery.py",
                 "v6_endpoint_hard_repair.py", "v6_endpoint_route_fresh.py")
        write(OUT / "controller_code.tsv", [dict(module=name, sha256=digest(file_root / name)) for name in names])
        write(OUT / "source_receipts.tsv", [dict(archive=d.name, sha256=digest(d / "FINAL.sha256"))
              for d in (PREVIOUS, RAW, TARGETED, PRECISION)])
        parents = (OUT, *OUT.glob("recovery/stage_*"), *OUT.glob("stages/stage_*"))
        files = {p for folder in parents for p in folder.iterdir() if p.is_file()
                 and p.suffix in (".tsv", ".html", ".svg", ".sha256") and p != final}
        files.update(OUT.glob("anchors/*/FREEZE.sha256"))
        files.update(OUT.glob("recovery/stage_*/*/pairs/*/*/ROUTE.sha256"))
        batch.write_seal(final, files)
        batch.check_seal(final)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("review", "launch", "pair", "control", "close"))
    parser.add_argument("number", type=int, nargs="?", default=0)
    args = parser.parse_args()
    if args.mode == "launch":
        dispatch(args.number)
    elif args.mode == "pair":
        run_pair(args.number)
    elif args.mode == "control":
        collect(args.number)
    else:
        run = Run(SOURCE)
        preflight(run)
        batch.check_seal(PREVIOUS / "FINAL.sha256")
        report(run, args.mode == "close")


if __name__ == "__main__":
    main()

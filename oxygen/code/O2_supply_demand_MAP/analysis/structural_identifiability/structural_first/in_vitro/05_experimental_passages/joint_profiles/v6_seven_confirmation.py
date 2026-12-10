"""Apply the preregistered seven-direction V6 release and closeout rules."""

import argparse
from html import escape
import math
from pathlib import Path
from shutil import copyfile

import calibrate_bootstrap as batch
from scan import ARCHIVES, Run, digest, read, write
from v6_closure_confirmation import forecast, union_rows
from v6_confirm_endpoints import point_key
from v6_panel import plot
from v6_precision_followup import OUT as PRECISION, utc
from v6_precision_pairs import bounds, decision
from v6_seven_fresh import OUT, SEALED, collect, freeze, preflight, run_pair, stage_dir, stage_tasks
from v6_seven_recovery import collect as collect_recovery
from v6_seven_recovery import stage_dir as recovery_dir
from v6_sides import SOURCE, inventory


CLOSURE = ARCHIVES / "20261204_v6_closure_confirmation_01"
RECOVERY = (
    ("p_mis_base", "Lower", .81, SEALED, "a81_p_mis_base_lower", 1, 3),
    ("mu_hp", "Upper", .24, SEALED, "a41_mu_hp_upper", 1, 8),
    ("k_o_mis", "Upper", .27, SEALED, "a61_k_o_mis_upper", 2, 13),
    ("p_wgd", "Upper", .99, SEALED, "a13_p_wgd_upper", 2, 7),
    ("n_O", "Lower", .41, SEALED, "a11_n_O_lower", 2, 23),
    ("buffer_smax", "Upper", .88, SEALED, "a12_buffer_smax_upper", 2, 16),
    ("gamma_mu", "Upper", 1., PRECISION, "a18_gamma_mu_upper", 2, 14),
)
DIRECTIONS = {(name, side) for name, side, *_ in RECOVERY}
FRESH = (
    (11, "p_mis_base", "Lower", .83, "Retained", 1400),
    (12, "mu_hp", "Upper", .24, "Excluded", 4600),
    (21, "k_o_mis", "Upper", .25, "Retained", 1400),
    (22, "p_wgd", "Upper", .97, "Retained", 1400),
    (23, "n_O", "Lower", .41, "Retained", 4600),
    (24, "buffer_smax", "Upper", .88, "Retained", 4600),
    (25, "gamma_mu", "Upper", 1., "Retained", 4600),
    (31, "k_o_mis", "Upper", .27, "Excluded", 4600),
    (32, "p_wgd", "Upper", .99, "Excluded", 4600),
    (33, "n_O", "Lower", .39, "Excluded", 3200),
)


def audit_row(directory, label):
    row, = (r for r in read(directory / "precision_audit.tsv") if r["anchor"] == label)
    return row


def frozen_audit(original, repairs, count):
    """Update only the disposition of the previously unresolved fresh slots."""
    assert len(repairs) == count
    assert len({r["seed"] for r in repairs}) == count
    assert {r["old_status"] for r in repairs} == {"unresolved"}
    assert all(int(r["replicate"]) > 199 for r in repairs)
    assert int(original["fresh_unresolved"]) == count
    threshold = float(original["observed_statistic"])
    verified = [float(r["statistic"]) for r in repairs if r["new_status"] == "verified"]
    assert all(math.isfinite(x) and x >= 0 for x in verified)
    above = sum(value >= threshold for value in verified)
    stats = dict(original, reviewed_pairs=count, newly_verified=len(verified), newly_exceeding=above,
                 newly_nonexceeding=len(verified)-above)
    verdicts = []
    for group, alpha in (("pooled", .05), ("fresh", .025)):
        total = int(original[group + "_total"])
        good = int(original[group + "_verified"]) + len(verified)
        unknown = int(original[group + "_unresolved"]) - len(verified)
        unrun = int(original[group + "_unrun"])
        exceed = int(original[group + "_exceedances"]) + above
        assert total == good + unknown + unrun
        interval = bounds(total, exceed, unknown + unrun, alpha)
        verdict = decision(interval)
        verdicts.append(verdict)
        updated = dict(verified=good, unresolved=unknown, exceedances=exceed, decision=verdict, **interval)
        stats.update({group + "_" + key: value for key, value in updated.items()})
    stats["decision"] = verdicts[0] if verdicts[0] == verdicts[1] else "Inconclusive"
    return stats


def evidence():
    results = {}
    for stage in (1, 2):
        folder = recovery_dir(stage)
        seal = folder / "COLLECT.sha256"
        if seal.is_file():
            batch.check_seal(seal)
            charge, = read(folder / "accounting.tsv")
            results[stage] = read(folder / "recovery_results.tsv"), charge["quality_pass"]
    recovered = {}
    for name, side, coord, directory, label, stage, count in RECOVERY:
        if stage not in results:
            continue
        prior = audit_row(directory, label)
        assert prior["parameter"] == name and prior["side"] == side
        assert math.isclose(float(prior["coordinate"]), coord, abs_tol=1e-12)
        rows, quality = results[stage]
        subset = [r for r in rows if r["source_anchor"] == label]
        if subset:
            row = frozen_audit(prior, subset, count)
            recovered[name] = dict(row, quality_pass=quality, numerical_decision=row["decision"],
                                   decision=row["decision"] if quality == "True" else "Inconclusive")
    fresh = {}
    for number, *_ in FRESH:
        folder = stage_dir(number)
        seal = folder / "COLLECT.sha256"
        if seal.is_file():
            batch.check_seal(seal)
            row, = read(folder / "anchor_results.tsv")
            charge, = read(folder / "accounting.tsv")
            quality = charge["quality_pass"]
            fresh[number] = dict(row, quality_pass=quality, numerical_decision=row["decision"],
                                 decision=row["decision"] if quality == "True" else "Inconclusive")
    return recovered, fresh


def snapshot(run, recovered, fresh):
    points = {point_key(r): r for r in read(SEALED / "tested_values.tsv")}
    prior_keys = {key for key, row in points.items() if row["decision"] == "Inconclusive"}
    for row in (*recovered.values(), *fresh.values()):
        key = point_key(row)
        assert key in prior_keys
        old = points[key]
        points[key] = dict(old, decision=row["decision"],
                           source="Frozen paired refit review or independent RED extension",
                           reason=(f'{row["pooled_decision"]} pooled and {row["fresh_decision"]} independent '
                                   f'at {row["pooled_total"]} pairs; quality pass {row["quality_pass"]}'))
    sides = {(r["parameter"], r["side"]): r for r in inventory(run, points.values())}
    for name, side in DIRECTIONS:
        row = sides[name, side]
        if row["possible_reentry"]:
            row.update(status="Unresolved", stop_reason="Sampled re-entry requires scientific review")
    return points, sides


def projected(row, target, sizes):
    """Choose and freeze the smallest approved block with concordant projected bounds."""
    last = {}
    for size in sizes:
        last = forecast(row, size)
        if last["pooled_decision"] == last["fresh_decision"] == target:
            return size, last
    return 0, last


def candidates(recovered, fresh, sides):
    gates = []
    for number, name, side, coord, target, cap in FRESH:
        gate = dict(stage=number, parameter=name, side=side, coordinate=coord,
                    target=target, maximum_new_pairs=cap, release_pairs=0, reason="")
        state = sides[name, side]
        rec = recovered.get(name)
        if number in fresh:
            gate["reason"] = "Collected: " + fresh[number]["decision"]
        elif (stage_dir(number) / "submission.tsv").is_file():
            gate["reason"] = "Already submitted; awaiting collection"
        elif state["possible_reentry"]:
            gate["reason"] = "Sampled re-entry requires scientific review"
        elif state["status"] != "Unresolved":
            gate["reason"] = "Endpoint has already met its criterion"
        elif rec is None:
            gate["reason"] = "Required archived-pair review has not been collected"
        elif rec["quality_pass"] != "True":
            gate["reason"] = "Archived-pair collection failed its technical quality gate"
        elif number == 11:
            if rec["decision"] == "Excluded":
                gate.update(release_pairs=1400, reason="Recovered .81 exclusion; .83 retention would close")
            else:
                gate["reason"] = "Recovered .81 pairs do not establish exclusion"
        elif number == 33:
            if fresh.get(23, {}).get("decision") == "Retained":
                old = audit_row(CLOSURE, "a13_n_O_lower")
                size, detail = projected(old, target, (cap,))
                gate.update(detail, release_pairs=size, reason="Companion .41 retained" if size
                            else "Archived .39 projection fails the precision gate")
            else:
                gate["reason"] = "Required .41 retention was not established"
        else:
            sizes = (3200, 4600) if number in (21, 22, 31, 32) else (cap,)
            direction = "Excluded" if number in (21, 22, 31, 32) else target
            size, detail = projected(rec, direction, sizes)
            gate.update(detail, projected_extension=size)
            if not size:
                gate["reason"] = "Recovered evidence does not justify an independent block"
            elif number in (21, 22):
                gate.update(release_pairs=1400, reason="Projected outer exclusion justifies testing the companion")
            elif number in (31, 32) and fresh.get(number - 10, {}).get("decision") != "Retained":
                gate["reason"] = "Required companion retention was not established"
            elif number == 25 and state["excluded"]:
                gate["reason"] = "Calibrated inner exclusion prevents classification as support to the fixed face"
            else:
                gate.update(release_pairs=size, reason="Projection and registered closing geometry passed")
        gates.append(gate)
    assert sum(r["release_pairs"] for r in gates) <= 35000
    return gates


def run_review(run):
    recovered, fresh = evidence()
    points, sides = snapshot(run, recovered, fresh)
    return recovered, fresh, points, sides, candidates(recovered, fresh, sides)


def dispatch(number):
    run = Run(SOURCE)
    preflight(run)
    _, _, points, _, gates = run_review(run)
    gate, = (r for r in gates if r["stage"] == number)
    if not gate["release_pairs"]:
        raise RuntimeError(gate["reason"])
    name, side, coord = gate["parameter"], gate["side"], gate["coordinate"]
    raw, = (r for r in points.values() if r["parameter"] == name
            and math.isclose(float(r["coordinate"]), coord, abs_tol=1e-12))
    # The earlier archive is authoritative for the source path and original decision.
    original, = (r for r in read(SEALED / "tested_values.tsv") if point_key(r) == point_key(raw))
    spec = dict(original, side=side)
    prior, repairs = None, None
    if number in (12, 23, 24, 25, 31, 32):
        entry, = (r for r in RECOVERY if r[0] == name)
        directory, label, recovery_stage = entry[3:6]
        prior, repairs = audit_row(directory, label), recovery_dir(recovery_stage)
    elif number == 33:
        prior = audit_row(CLOSURE, "a13_n_O_lower")
    folder = stage_dir(number)
    folder.mkdir(parents=True, exist_ok=True)
    write(folder / "release_gate.tsv", [gate])
    prepared = freeze(run, spec, number, 1, gate["release_pairs"], prior, recovery_stage=repairs)
    stage_tasks([prepared], number)


def report(run, terminal=False):
    final = OUT / "FINAL.sha256"
    if final.is_file():
        batch.check_seal(final)
        return
    recovered, fresh, points, sides, gates = run_review(run)
    if terminal:
        assert {r[0] for r in RECOVERY} == set(recovered), "Archived-pair checks are not complete"
        assert all(not r["release_pairs"] for r in gates), "A registered fresh block remains eligible"
        assert all(not (stage_dir(number) / "submission.tsv").exists() or number in fresh
                   for number, *_ in FRESH), "A submitted fresh block is not collected"
    OUT.mkdir(parents=True, exist_ok=True)
    old = {(r["parameter"], r["side"]): r for r in read(SEALED / "endpoint_status.tsv")}
    assert {key for key, row in old.items() if row["status"] == "Unresolved"} == DIRECTIONS
    assert all(row["status"] == old[key]["status"] for key, row in sides.items() if key not in DIRECTIONS)
    assert all(float(row["domain_bound"]) == float(old[key]["domain_bound"]) for key, row in sides.items())
    closing = []
    for key in DIRECTIONS:
        row = sides[key]
        history = [r for r in gates if (r["parameter"], r["side"]) == key]
        closing.append(dict(row, latest_evidence=" | ".join(
            f'{r["coordinate"]}: {r["reason"]}' for r in history)))
    closing.sort(key=lambda r: r["parameter"])
    count = sum(row["status"] != "Unresolved" for row in closing)
    writes = {
        "endpoint_status.tsv": list(sides.values()), "requested_endpoints.tsv": closing,
        "tested_values.tsv": list(points.values()), "branch_decisions.tsv": union_rows(gates),
        "recovery_precision.tsv": union_rows(list(recovered.values())),
        "precision_audit.tsv": union_rows(list(fresh.values())),
    }
    for name, rows in writes.items():
        if rows:
            write(OUT / name, rows)
    copyfile(SEALED / "domain_audit.tsv", OUT / "domain_audit.tsv")
    scheduler_rows = [r for parent in (OUT / "stages", OUT / "recovery")
                      for p in sorted(parent.glob("stage_*/accounting.tsv")) for r in read(p)]
    write(OUT / "resources.tsv", [dict(
        reviewed_frozen_pairs=sum(int(r["tasks"]) for r in scheduler_rows if "new_optimizer_starts" in r),
        recovered_frozen_pairs=sum(int(r["newly_verified"]) for r in recovered.values()),
        supplemental_optimizer_starts=sum(int(r.get("new_optimizer_starts", 0)) for r in scheduler_rows),
        red_task_core_hours=sum(float(r["red_core_hours"]) for r in scheduler_rows),
        red_task_failures=sum(int(r["red_task_nonzero_exits"]) for r in scheduler_rows),
        collected_fresh_anchors=len(fresh),
        new_draws=sum(int(r["fresh_total"]) for r in fresh.values()))])
    write(OUT / "progress.tsv", [dict(newly_confirmed=count, confirmed_of_original_17=10+count,
              still_unresolved=7-count, status="Closed" if terminal else "In progress", updated_utc=utc())])
    svg, _ = plot(list(sides.values()), list(points.values()), run.conf, OUT / "panel_a_data.tsv")
    (OUT / "endpoint_figure.svg").write_text(svg + "\n")
    body = []
    for row in closing:
        cells = "".join(f"<td>{escape(str(row[key]))}</td>" for key in
                        ("parameter", "side", "status", "supported", "excluded", "width", "latest_evidence"))
        body.append(f"<tr>{cells}</tr>")
    links = [n for n in (*writes, "resources.tsv", "domain_audit.tsv", "model_execution.tsv")
             if (OUT / n).exists()]
    link_html = " · ".join(f'<a href="{name}">{name}</a>' for name in links)
    (OUT / "REPORT.html").write_text(
        '<!doctype html><html lang="en"><head><meta charset="utf-8"><title>V6 endpoint confirmation</title>'
        '<style>body{font:16px system-ui;max-width:78rem;margin:2rem auto}table{border-collapse:collapse}'
        'td,th{padding:.5rem;text-align:left;border-bottom:1px solid #ccc}svg{max-width:100%}</style></head>'
        '<body><h1>V6 three-readout endpoint confirmation</h1>'
        f'<p>{count} of seven directions were newly confirmed. {10+count} of the original 17 are confirmed. '
        'Corrected visible counts, death classifications and chromosome counts were scored jointly under strict '
        'donor inheritance. Numerical nonacceptance leaves the corresponding tail outcome unknown.</p>'
        f'{svg}<table><tr><th>Parameter</th><th>Direction</th><th>Status</th><th>Retained</th>'
        '<th>Excluded</th><th>Scaled width</th><th>Gate record</th></tr>' + "".join(body) +
        f'</table><p>{link_html}</p></body></html>\n')
    if terminal:
        input_rows = [{
            "archive": base.name, "seal_sha256": digest(base / "FINAL.sha256"),
        } for base in (SEALED, CLOSURE, PRECISION)]
        write(OUT / "source_receipts.tsv", input_rows)
        source_dir = Path(__file__).resolve().parent
        names = ("v6_seven_confirmation.py", "v6_seven_fresh.py", "v6_seven_recovery.py")
        write(OUT / "controller_code.tsv", [
            dict(module=name, sha256=digest(source_dir / name)) for name in names])
        parents = (OUT, *OUT.glob("recovery/stage_*"), *OUT.glob("stages/stage_*"))
        files = {p for parent in parents for p in parent.iterdir() if p.is_file()
                 and p.suffix in (".tsv", ".sha256", ".svg", ".html") and p.name != "FINAL.sha256"}
        files.update(OUT.glob("anchors/*/FREEZE.sha256"))
        files.update(OUT.glob("recovery/stage_*/*/pairs/*/*/RECEIPT.sha256"))
        batch.write_seal(final, files)
        batch.check_seal(final)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("review", "launch", "pair", "control", "recover-collect", "close"))
    parser.add_argument("number", type=int, nargs="?", default=0)
    args = parser.parse_args()
    if args.mode == "launch":
        dispatch(args.number)
    elif args.mode == "pair":
        run_pair(args.number)
    elif args.mode == "control":
        collect(args.number)
    elif args.mode == "recover-collect":
        collect_recovery(args.number)
    else:
        run = Run(SOURCE)
        preflight(run)
        report(run, args.mode == "close")


if __name__ == "__main__":
    main()

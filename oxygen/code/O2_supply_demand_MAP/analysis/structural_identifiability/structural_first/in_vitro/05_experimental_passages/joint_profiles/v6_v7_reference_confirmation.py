"""Close the V6 archived-pair review with at most one disjoint confirmation."""

import argparse
from html import escape
import os
from pathlib import Path
from shutil import copyfile

import calibrate_bootstrap as batch
from scan import ARCHIVES, Run, digest, read, write
from v6_closure_confirmation import union_rows
from v6_confirm_endpoints import point_key
import v6_endpoint_route_fresh as fresh_worker
from v6_endpoint_routes import design, repaired, row_for
from v6_pair_array import locked
from v6_panel import plot
from v6_precision_followup import OUT as PRECISION, utc
from v6_seven_fresh import preflight
from v6_sides import SOURCE, inventory
from v6_v7_reference_recovery import OUT, stage_dir as archive_stage


PREVIOUS = ARCHIVES / "20261205_v6_endpoint_routes_01"
V7_REFERENCE = ARCHIVES / "20261204_v7_four_direction_confirmation_01"
V7_RECEIPT_SHA256 = "a893b1bd51549d11b0b6570a7db79325734fb7202025b9f115bc6c539821cdad"
CONFIRM_STAGE = 31
NEW_PAIRS = 4600
EXPECTED = {
    "p_mis_base": ("a81_p_mis_base_lower", "recovery_precision.tsv", 1),
    "buffer_smax": ("a23_buffer_smax_upper", "precision_audit.tsv", 85),
    "p_wgd": ("a12_p_wgd_upper", "screening_audit.tsv", 4),
}


def configure_worker():
    """Bind the unchanged prior worker to this command's isolated archive and seed root."""
    fresh_worker.OUT = OUT
    fresh_worker.SEALED = PREVIOUS
    fresh_worker.ROOT_SEED = 2046120503
    fresh_worker.MODULE = Path(__file__).name


def reference_receipt():
    receipt = V7_REFERENCE / "run_receipt.tsv"
    if not receipt.exists():
        base = Path(os.environ["V6_ROOT"]).parent / "20261127_joint_flow_support_v7_hpc_01"
        receipt = base / "results/synthetic_identifiability" / V7_REFERENCE.name / "run_receipt.tsv"
    assert digest(receipt) == V7_RECEIPT_SHA256
    return dict(archive=V7_REFERENCE.name, receipt=receipt.name, sha256=digest(receipt),
                use="V7 planning reference only")


def read_recovery():
    folder = archive_stage(1)
    if not (folder / "COLLECT.sha256").is_file():
        return {}, {}
    batch.check_seal(folder / "COLLECT.sha256")
    charge, = read(folder / "accounting.tsv")
    summary = read(folder / "recovery_results.tsv")
    assert len(summary) == int(charge["tasks"]) == 90
    assert len({row["seed"] for row in summary}) == 90
    updated = {}
    for parameter, (label, ledger, count) in EXPECTED.items():
        group = [row for row in summary if row["parameter"] == parameter]
        assert len(group) == count
        assert all(row["source_anchor"] == label for row in group)
        base = row_for(PREVIOUS, ledger, label)
        updated[parameter] = repaired(base, group, charge["quality_pass"])
    return updated, charge


def read_confirmation():
    folder = fresh_worker.stage_dir(CONFIRM_STAGE)
    if not (folder / "COLLECT.sha256").is_file():
        return {}, {}
    batch.check_seal(folder / "COLLECT.sha256")
    charge, = read(folder / "accounting.tsv")
    result, = read(folder / "anchor_results.tsv")
    assert result["phase"] == "Confirmation" and result["parameter"] == "buffer_smax"
    assert float(result["coordinate"]) == .89
    assert int(result["fresh_total"]) == int(charge["tasks"]) == NEW_PAIRS
    assert int(result["pooled_total"]) == 1599+NEW_PAIRS
    if charge["quality_pass"] != "True":
        result = dict(result, decision="Inconclusive", quality_pass=False)
    else:
        result = dict(result, quality_pass=True)
    return result, charge


def evaluate(run, recovery, confirmation):
    old = {(row["parameter"], row["side"]): row for row in read(PREVIOUS / "endpoint_status.tsv")}
    open_sides = {key for key, row in old.items() if row["status"] == "Unresolved"}
    assert len(open_sides) == 7
    points = {point_key(row): row for row in read(PREVIOUS / "tested_values.tsv")}
    # The p_wgd rows are screening evidence and cannot enter the endpoint inventory.
    for row in (*(recovery[name] for name in ("p_mis_base", "buffer_smax") if name in recovery),
                *((confirmation,) if confirmation else ())):
        key = point_key(row)
        assert key in points and points[key]["decision"] == "Inconclusive"
        points[key] = dict(points[key], decision=row["decision"], source="V6 registered frozen-pair follow-up",
                           reason=(f'{row["pooled_decision"]} pooled and {row["fresh_decision"]} independent; '
                                   f'accepted verdict {row["decision"]}'))
    sides = {(row["parameter"], row["side"]): row for row in inventory(run, points.values())}
    for key, row in sides.items():
        assert float(row["domain_bound"]) == float(old[key]["domain_bound"])
        if key not in open_sides:
            assert row["status"] == old[key]["status"]
        elif row["possible_reentry"]:
            row.update(status="Unresolved", stop_reason="Sampled re-entry requires an ordered-component audit")
    return points, sides, open_sides


def gates(recovery, confirmation, sides):
    a = recovery.get("p_mis_base", {})
    b = recovery.get("buffer_smax", {})
    wgd = recovery.get("p_wgd", {})
    endpoint = sides["buffer_smax", "Upper"]
    blocked = endpoint["possible_reentry"]
    old_outer = row_for(PREVIOUS, "recovery_precision.tsv", "a14_buffer_smax_upper")
    intended = design(old_outer, "Excluded")
    pending = (fresh_worker.stage_dir(CONFIRM_STAGE) / "submission_intent.tsv").is_file()
    released = (b.get("decision") == "Retained" and b["fresh_recovered_exceedances"] >= 17
                and endpoint["status"] == "Unresolved"
                and intended["needed"] == NEW_PAIRS and not pending and not blocked)
    if confirmation:
        buffer_reason = f'.89 fixed confirmation collected: {confirmation["decision"]}'
    elif blocked:
        buffer_reason = "Sampled re-entry requires scientific review"
    elif pending:
        buffer_reason = ".89 confirmation submitted; await sealed collection"
    elif released:
        buffer_reason = ".87 retained and the registered .89 fixed block passes power"
    elif endpoint["status"] != "Unresolved":
        buffer_reason = "The endpoint already meets the registered resolution"
    else:
        buffer_reason = ".87 archived confirmation has not established concordant retention"
    p_reason = ("Present a separate .83 design; no new pairs authorized" if a.get("decision") == "Excluded"
                else ".81 archived exclusion has not been established")
    wgd_reason = ("Present a separate two-anchor design; no new pairs authorized"
                  if wgd.get("quality_pass") == "True" and wgd.get("fresh_recovered_exceedances") == 4
                  else ".98 screening remains below the registered two-anchor gate")
    return [
        dict(parameter="p_mis_base", side="Lower", archive_coordinate=.81, new_coordinate=.83, authorized_draws=0,
             reason=p_reason),
        dict(parameter="buffer_smax", side="Upper", archive_coordinate=.87, new_coordinate=.89,
             authorized_draws=NEW_PAIRS if released else 0, reason=buffer_reason, **intended),
        dict(parameter="p_wgd", side="Upper", archive_coordinate=.98, new_coordinate=.99, authorized_draws=0,
             reason=wgd_reason),
        dict(parameter="k_o_mis", side="Upper", authorized_draws=0,
             reason="Reuse .25 exclusion; existing .23/.24 evidence has not established a closing retention flank"),
        dict(parameter="mu_hp", side="Upper", authorized_draws=0,
             reason="Existing .24 evidence falls short of the robustness gate"),
        dict(parameter="n_O", side="Lower", authorized_draws=0,
             reason="Existing .40 evidence falls short of the robustness gate"),
        dict(parameter="gamma_mu", side="Upper", authorized_draws=0,
             reason="The .96 screen cannot qualify .95 for the two-anchor route; the exact face remains open"),
    ]


def other_route_estimates(recovery):
    rows = []
    if recovery.get("p_mis_base", {}).get("decision") == "Excluded":
        entry, = (row for row in read(PREVIOUS / "tested_values.tsv") if row["parameter"] == "p_mis_base"
                  and abs(float(row["coordinate"])-.83) < 1e-12)
        packet = ARCHIVES / entry["packet"]
        table = packet / "calibration.tsv"
        if table.exists():
            old, = read(table)
        else:
            old = row_for(packet.parents[1], "anchor_results.tsv", packet.name)
        sizes = {"total": old["frozen"], "exceedances": old["verified_exceedances"],
                 "unresolved": old["unresolved"], "unrun": old["unrun"]}
        assert int(sizes["total"]) == 199
        assumed = {f"{group}_{k}": value for group in ("pooled", "fresh") for k, value in sizes.items()}
        rows.append(dict(parameter="p_mis_base", coordinate=.83, target="Retained", **design(assumed, "Retained"),
                         authorized_draws=0, evidence="Historical 199-pair planning estimate; require separate approval"))
    wgd = recovery.get("p_wgd", {})
    if wgd.get("quality_pass") == "True" and wgd.get("fresh_recovered_exceedances") == 4:
        screened = design(wgd, "Retained", from_screen=True)
        prior = next(row for row in read(ARCHIVES / "20261205_v6_seven_confirmation_01/recovery_precision.tsv")
                     if row["parameter"] == "p_wgd" and abs(float(row["coordinate"])-.99) < 1e-12)
        outer = design(prior, "Excluded")
        for x, target, prospective in ((.98, "Retained", screened), (.99, "Excluded", outer)):
            rows.append(dict(parameter="p_wgd", coordinate=x, target=target, **prospective, authorized_draws=0,
                             evidence="Two-anchor planning estimate; screen excluded from any future confirmation"))
    return union_rows(rows)


def launch(run):
    with locked(OUT / ".reference_release.lock"):
        recovery, _ = read_recovery()
        completed, _ = read_confirmation()
        _, sides, _ = evaluate(run, recovery, completed)
        release = next(row for row in gates(recovery, completed, sides) if row["parameter"] == "buffer_smax")
        if release["authorized_draws"] != NEW_PAIRS:
            raise RuntimeError(release["reason"])
        point, = (row for row in read(PREVIOUS / "tested_values.tsv") if row["parameter"] == "buffer_smax"
                  and abs(float(row["coordinate"])-.89) < 1e-12)
        known = row_for(PRECISION, "precision_audit.tsv", "a14_buffer_smax_upper")
        folder = fresh_worker.stage_dir(CONFIRM_STAGE)
        folder.mkdir(parents=True, exist_ok=True)
        write(folder / "release_gate.tsv", [release])
        spec = fresh_worker.freeze(run, point, "Upper", CONFIRM_STAGE, "Confirmation", NEW_PAIRS,
                                   archived=(PRECISION, "a14_buffer_smax_upper", known),
                                   overlays=(PREVIOUS / "recovery/stage_04",))
        print(fresh_worker.stage_tasks(spec), flush=True)


def report(run, terminal=False):
    final = OUT / "FINAL.sha256"
    if final.is_file():
        batch.check_seal(final)
        return
    recovery, archived_charge = read_recovery()
    result, new_charge = read_confirmation()
    points, sides, focus = evaluate(run, recovery, result)
    releases = gates(recovery, result, sides)
    if terminal:
        assert len(recovery) == 3 and not any(row["authorized_draws"] for row in releases)
        pending = (fresh_worker.stage_dir(CONFIRM_STAGE) / "submission_intent.tsv").exists()
        assert not pending or result
    OUT.mkdir(parents=True, exist_ok=True)
    details = {(row["parameter"], row["side"]): row["reason"] for row in releases}
    requested = [dict(sides[key], disposition=details[key]) for key in sorted(focus)]
    count = sum(row["status"] != "Unresolved" for row in requested)
    tables = {
        "endpoint_status.tsv": list(sides.values()), "requested_endpoints.tsv": requested,
        "tested_values.tsv": list(points.values()), "branch_decisions.tsv": union_rows(releases),
        "recovery_precision.tsv": union_rows(list(recovery.values())),
        "precision_audit.tsv": [result] if result else [],
        "future_route_estimates.tsv": other_route_estimates(recovery),
    }
    for filename, rows in tables.items():
        if rows:
            write(OUT / filename, rows)
    copyfile(PREVIOUS / "domain_audit.tsv", OUT / "domain_audit.tsv")
    resources = dict(
        archived_pairs=int(archived_charge.get("tasks", 0)), archived_verified=int(archived_charge.get("verified", 0)),
        archived_unresolved=int(archived_charge.get("unresolved", 0)),
        archived_starts=int(archived_charge.get("new_optimizer_starts", 0)),
        screening_pairs=0, confirmation_pairs=int(new_charge.get("tasks", 0)),
        new_verified=int(new_charge.get("verified", 0)), new_unresolved=int(new_charge.get("unresolved", 0)),
        new_unrun=int(new_charge.get("unrun", 0)),
        red_failed_tasks=sum(int(row.get("red_task_nonzero_exits", 0)) for row in (archived_charge, new_charge)),
        red_core_hours=sum(float(row.get("red_core_hours", 0)) for row in (archived_charge, new_charge)))
    write(OUT / "resources.tsv", [resources])
    write(OUT / "progress.tsv", [dict(newly_confirmed=count, confirmed_of_original_17=10+count,
               still_unresolved=7-count, status="Closed" if terminal else "In progress", updated_utc=utc())])
    svg, _ = plot(list(sides.values()), list(points.values()), run.conf, OUT / "panel_a_data.tsv")
    (OUT / "endpoint_figure.svg").write_text(svg + "\n")
    columns = ("parameter", "side", "status", "supported", "excluded", "width", "disposition")
    rows = "".join("<tr>" + "".join(f"<td>{escape(str(row[k]))}</td>" for k in columns) + "</tr>"
                   for row in requested)
    links = " · ".join(f'<a href="{name}">{name}</a>' for name in (*tables, "resources.tsv", "domain_audit.tsv",
                      "controller_accounting.tsv", "model_execution.tsv") if (OUT / name).is_file())
    (OUT / "REPORT.html").write_text(
        '<!doctype html><html lang="en"><head><meta charset="utf-8"><title>V6 archived endpoint review</title>'
        '<style>body{font:16px system-ui;max-width:82rem;margin:2rem auto}table{border-collapse:collapse}'
        'td,th{border-bottom:1px solid #ccc;padding:.5rem;text-align:left}svg{max-width:100%}</style></head><body>'
        '<h1>V6 three-readout archived endpoint review</h1>'
        f'<p>{count} of seven directions met the registered criterion in this round. '
        f'{10+count} of the original 17 directions are confirmed. Corrected visible counts, death '
        'classifications and chromosome counts were scored jointly under strict donor inheritance.</p>'
        '<p>V7 informed review priorities. Every endpoint decision in this report uses only V6 fits and '
        'original V6 observation hashes. Screen outcomes are used for planning only. A bracket requires '
        'concordant failure-inclusive calibration and a scaled width of at most 0.02.</p>'
        f'{svg}<table><tr><th>Parameter</th><th>Side</th><th>Status</th><th>Retained</th><th>Excluded</th>'
        f'<th>Width</th><th>Review disposition</th></tr>{rows}</table><p>{links}</p></body></html>\n')
    if terminal:
        folder = Path(__file__).resolve().parent
        modules = (Path(__file__).name, "v6_v7_reference_recovery.py", "v6_v7_reference_hard_repair.py",
                   "v6_endpoint_route_fresh.py", "v6_endpoint_routes.py")
        write(OUT / "controller_code.tsv", [dict(module=name, sha256=digest(folder / name)) for name in modules])
        sources = [(PREVIOUS, "V6 previous terminal state"), (PRECISION, "V6 archived .89 calibration")]
        write(OUT / "source_receipts.tsv", [*(dict(archive=path.name, receipt="FINAL.sha256",
              sha256=digest(path / "FINAL.sha256"), use=use) for path, use in sources), reference_receipt()])
        parents = (OUT, *OUT.glob("recovery/stage_*"), *OUT.glob("stages/stage_*"))
        files = {p for source in parents for p in source.iterdir() if p.is_file()
                 and p.suffix in (".tsv", ".sha256", ".svg", ".html") and p != final}
        files.update(OUT.glob("anchors/*/FREEZE.sha256"))
        files.update(OUT.glob("recovery/stage_*/*/pairs/*/*/V7_RECOVERY.sha256"))
        batch.write_seal(final, files)
        batch.check_seal(final)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("review", "launch", "pair", "control", "close"))
    parser.add_argument("stage", nargs="?", type=int, default=CONFIRM_STAGE, choices=(CONFIRM_STAGE,))
    args = parser.parse_args()
    configure_worker()
    if args.mode == "pair":
        fresh_worker.run_pair(args.stage)
    elif args.mode == "control":
        fresh_worker.collect(args.stage)
    else:
        run = Run(SOURCE)
        preflight(run)
        batch.check_seal(PREVIOUS / "FINAL.sha256")
        if args.mode == "launch":
            launch(run)
        else:
            report(run, terminal=args.mode == "close")


if __name__ == "__main__":
    main()

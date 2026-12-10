"""Review and execute one closing route for the V6 anchor-rotation release."""

import argparse
from html import escape
from pathlib import Path
from shutil import copyfile

from scipy.stats import binom

import calibrate_bootstrap as batch
from scan import ARCHIVES, Run, digest, read, write
from v6_anchor_rotation_runtime import (OUT, collect, freeze, freeze_observed, observed_anchor, observed_point,
                                        prepare_observed, reference_p_mis_archive, registered_point,
                                        run_pair, stage_dir, stage_tasks, submit)
from v6_closure_confirmation import union_rows
from v6_confirm_endpoints import point_key
from v6_endpoint_routes import count_threshold
from v6_pair_array import locked
from v6_panel import plot
from v6_precision_followup import audit_observed, utc
from v6_seven_fresh import preflight
from v6_sides import SOURCE, inventory


PREVIOUS = ARCHIVES / "20261205_v6_v7_reference_01"
SIZES = (3200, 4600, 6400, 9600, 12800)
SCREEN_LIMIT = 2400
CONFIRM_LIMIT = 12800
SCREENS = {
    11: ("p_mis_base", "Lower", .83, "Retained"),
    12: ("buffer_smax", "Upper", .885, "Excluded"),
    13: ("buffer_smax", "Upper", .865, "Retained"),
    14: ("k_o_mis", "Upper", .24, "Retained"),
    15: ("p_wgd", "Upper", .93, "Excluded"),
    16: ("p_wgd", "Upper", .91, "Retained"),
    17: ("gamma_mu", "Upper", .71, "Excluded"),
    18: ("gamma_mu", "Upper", .69, "Retained"),
}
CONFIRM = {**{n+11: spec for n, spec in SCREENS.items()},
           21: ("p_mis_base", "Lower", .81, "Excluded")}
ROUTES = (("p_mis_base", (21, 22)), ("buffer_smax", (23, 24)), ("k_o_mis", (25,)),
          ("gamma_mu", (28, 29)), ("p_wgd", (26, 27)))
OBSERVED = {(.865): 1, (.885): 2}


def point(name, x):
    return observed_point(OBSERVED[x]) if name == "buffer_smax" else registered_point(name, x)


def register(run):
    preflight(run)
    batch.check_seal(PREVIOUS / "FINAL.sha256")
    OUT.mkdir(parents=True, exist_ok=True)
    seal = OUT / "PROTOCOL.sha256"
    if seal.is_file():
        batch.check_seal(seal)
        return
    rows = []
    for n, (name, side, x, target) in {**SCREENS, **CONFIRM}.items():
        new = name == "buffer_smax"
        existing = registered_point(name, x) if not new else None
        if new:
            path, receipt, verdict = "", "", "Requires measured-data qualification"
        else:
            path = existing["packet"]
            if n == 21:
                (whole, label, audit), _ = reference_p_mis_archive()
                assert path == str((whole / "anchors" / label).relative_to(ARCHIVES))
                anchored = ARCHIVES / audit["packet"]
            else:
                anchored = ARCHIVES / path
            batch.check_seal(anchored / "FREEZE.sha256")
            check = audit_observed(anchored, run, name, float(existing["value"]))
            receipt = check["observed_seal_sha256"]
            verdict = "Verified"
        rows.append(dict(stage=n, parameter=name, side=side, coordinate=x, target=target,
                         phase="Screening" if n in SCREENS else "Confirmation",
                         packet=path, generator_sha256=receipt, source_status=verdict))
    write(OUT / "protocol.tsv", rows)
    write(OUT / "source_receipts.tsv", [dict(archive=PREVIOUS.name, sha256=digest(PREVIOUS / "FINAL.sha256"),
                                           condition="V6 counts, death and chromosomes, strict donor inheritance")])
    write(OUT / "limits.tsv", [dict(screen_block=600, screening_pairs=SCREEN_LIMIT, maximum_routes=1,
         confirmation_pairs=CONFIRM_LIMIT, minimum_base_power=.8, minimum_stress_power=.5,
         screening_stress=.005, large_archived_stress=.0025, bracket_width=.02)])
    freeze_observed()
    files = [OUT / name for name in ("protocol.tsv", "source_receipts.tsv", "limits.tsv")]
    files.append(OUT / "observed" / "PLAN.sha256")
    batch.write_seal(seal, files)


def observed_states():
    result = {}
    for x, number in OBSERVED.items():
        folder = observed_anchor(number)
        if (folder / "FREEZE.sha256").is_file():
            batch.check_seal(folder / "FREEZE.sha256")
            result[x] = "Verified" if observed_point(number) is not None else "Held"
        else:
            result[x] = "Pending"
    return result


def evidence():
    results = {}
    for n in (*SCREENS, *CONFIRM):
        directory = stage_dir(n)
        if (directory / "COLLECT.sha256").exists():
            batch.check_seal(directory / "COLLECT.sha256")
            row, = read(directory / "anchor_results.tsv")
            charge, = read(directory / "accounting.tsv")
            assertion = SCREENS.get(n) or CONFIRM[n]
            assert row["parameter"] == assertion[0] and abs(float(row["coordinate"])-assertion[2]) < 1e-12
            quality = charge["quality_pass"] == "True"
            results[n] = dict(row, quality_pass=quality,
                              decision=row["decision"] if quality else "Inconclusive")
    return results


def design(row, target, screen):
    empty = dict(needed=0, power="", stressed_power="", planning_rate="", stress="", tested_size="")
    if row is None or row.get("quality_pass", True) is False:
        return empty
    retain = target == "Retained"
    old_n, old_k, old_u, old_missing = (int(row["pooled_" + x]) for x in
                                       ("total", "exceedances", "unresolved", "unrun"))
    n, k, u, missing = (int(row["fresh_" + x]) for x in
                       ("total", "exceedances", "unresolved", "unrun"))
    assert n > 0
    u += missing
    old_u += old_missing
    effective = (k if retain else k+u)/n
    if screen:
        pooled = (old_k if retain else old_k+old_u)/old_n
        effective = min(effective, pooled) if retain else max(effective, pooled)
        old_n, old_k, old_u = old_n-n, old_k-k, old_u-u
    assert 0 <= old_k <= old_k+old_u <= old_n
    shift = .005 if screen or n < 1400 else .0025
    stress = max(0, effective-shift) if retain else min(1, effective+shift)
    for size in SIZES:
        pooled = count_threshold(old_n+size, .05, retain)
        new = count_threshold(size, .025, retain)
        if retain:
            cutoff = max(new, pooled-old_k)
            base, adverse = (float(binom.sf(cutoff-1, size, rate)) for rate in (effective, stress))
        else:
            cutoff = min(new, pooled-old_k-old_u)
            base, adverse = (float(binom.cdf(cutoff, size, rate)) for rate in (effective, stress))
        passing = base >= .8 and adverse >= .5
        summary = dict(needed=size if passing else 0, power=base, stressed_power=adverse,
                       planning_rate=effective, stress=shift, tested_size=size, new_count_cutoff=cutoff)
        if passing:
            return summary
    return summary


def designs(results):
    archive, = (row for row in read(PREVIOUS / "recovery_precision.tsv") if row["parameter"] == "p_mis_base")
    return {21: design(archive, "Excluded", False),
            **{n+11: design(results.get(n), spec[3], True) for n, spec in SCREENS.items()}}


def state(run, results):
    old = {(row["parameter"], row["side"]): row for row in read(PREVIOUS / "endpoint_status.tsv")}
    focus = {key for key, row in old.items() if row["status"] == "Unresolved"}
    assert len(focus) == 7
    points = {point_key(row): row for row in read(PREVIOUS / "tested_values.tsv")}
    for number in CONFIRM:
        if number in results:
            row = results[number]
            k = point_key(row)
            path = OUT / "anchors" / row["anchor"]
            points[k] = dict(parameter=row["parameter"], value=row["value"], coordinate=row["coordinate"],
                             decision=row["decision"], source="V6 independent anchor-rotation confirmation",
                             packet=str(path.relative_to(ARCHIVES)),
                             reason=f'{row["pooled_decision"]} pooled, {row["fresh_decision"]} independent')
    sides = {(row["parameter"], row["side"]): row for row in inventory(run, points.values())}
    for key, row in sides.items():
        assert float(row["domain_bound"]) == float(old[key]["domain_bound"])
        if key not in focus:
            assert row["status"] == old[key]["status"]
        elif row["possible_reentry"]:
            row.update(status="Unresolved", stop_reason="Sampled re-entry requires a support-component audit")
    return points, sides, focus


def submitted(number):
    return (stage_dir(number) / "submission_intent.tsv").is_file()


def route_inventory(estimates, sides):
    answer = []
    for name, chain in ROUTES:
        sizes = [int(estimates[n]["needed"]) for n in chain]
        side = sides[name, CONFIRM[chain[0]][1]]
        complete = (all(sizes) and sum(sizes) <= CONFIRM_LIMIT
                    and side["status"] == "Unresolved" and not side["possible_reentry"])
        answer.append(dict(route=name, chain=" ".join(map(str, chain)), sizes=" ".join(map(str, sizes)),
                           total=sum(sizes), eligible=bool(complete),
                           worst_stressed=min(float(estimates[n]["stressed_power"]) for n in chain)
                           if all(sizes) else 0.))
    return answer


def release_state(results, estimates, sides, observed):
    screen_used = sum(600 for n in SCREENS if submitted(n))
    committed = read(OUT / "confirmation_route.tsv")
    route_status = route_inventory(estimates, sides)
    assert screen_used <= SCREEN_LIMIT
    gates = {}
    for n, (name, side, x, target) in {**SCREENS, **CONFIRM}.items():
        gates[n] = dict(stage=n, parameter=name, side=side, coordinate=x, target=target, release_pairs=0,
                        phase="Screening" if n in SCREENS else "Confirmation", reason="Awaiting registered evidence")
        if n in CONFIRM:
            gates[n].update(estimates[n])
        if n in results:
            gates[n]["reason"] = ("Screen completed; planning only" if n in SCREENS
                                  else f'Confirmation collected: {results[n]["decision"]}')
        elif submitted(n):
            gates[n]["reason"] = "Submitted; awaiting sealed collection"
    remaining = SCREEN_LIMIT-screen_used

    def release(n, reason, size=600):
        assert n not in results and not submitted(n)
        gates[n].update(release_pairs=size, reason=reason)

    if not committed:
        if remaining >= 600 and not submitted(11):
            release(11, "Historical .83 generating fit and original 199 qualified")
        if remaining >= 1200 and not submitted(12) and all(x == "Verified" for x in observed.values()):
            release(12, "Both new observed fits qualified; screen the outer flank first")
        if observed.get(.885) == "Held" or observed.get(.865) == "Held":
            gates[12]["reason"] = "A buffer observed fit failed qualification"
        if remaining >= 600 and not submitted(13) and 12 in results:
            n = estimates[23]["needed"]
            if n and n+SIZES[0] <= CONFIRM_LIMIT and observed[.865] == "Verified":
                release(13, "Outer screen is viable and leaves room for the inner anchor")
            else:
                gates[13]["reason"] = "Outer screen does not leave a viable two-anchor confirmation"
        primary_ready = all(x != "Pending" for x in observed.values()) and 11 in results
        primary_ready &= (any(x == "Held" for x in observed.values())
                          or (12 in results and (13 in results or gates[13]["release_pairs"] == 0
                                                and not (submitted(13) and 13 not in results))))
        # Give the registered alternatives a single, deterministic queue.
        if primary_ready and not any(row["eligible"] for row in route_status):
            reserve_busy = any(submitted(n) and n not in results for n in (14, 15, 16, 17, 18))
            if not reserve_busy:
                if 17 in results and not submitted(18) and estimates[28]["needed"] and (
                        estimates[28]["needed"]+SIZES[0] <= CONFIRM_LIMIT) and remaining >= 600:
                    release(18, "Gamma outer screen passed; complete the reserve route")
                elif 15 in results and not submitted(16) and estimates[26]["needed"] and (
                        estimates[26]["needed"]+SIZES[0] <= CONFIRM_LIMIT) and remaining >= 600:
                    release(16, "WGD outer screen passed; complete the reserve route")
                elif remaining >= 1200 and not submitted(17) and not sides["gamma_mu", "Upper"]["possible_reentry"]:
                    release(17, "Primary routes held; screen the Gamma reserve outer anchor")
                elif remaining >= 1200 and not submitted(15) and not sides["p_wgd", "Upper"]["possible_reentry"]:
                    release(15, "Primary routes held; screen the WGD reserve outer anchor")
                elif remaining >= 600 and not submitted(14) and not sides["k_o_mis", "Upper"]["possible_reentry"]:
                    release(14, "Primary routes held; screen the single-anchor k_o_mis reserve")

        screen_pending = any(submitted(n) and n not in results for n in SCREENS)
        screen_ready = any(gates[n]["release_pairs"] for n in SCREENS)
        if primary_ready and not screen_pending and not screen_ready:
            viable = [row for row in route_status if row["eligible"]]
            if viable:
                best = min(viable, key=lambda row: (row["total"], -row["worst_stressed"], row["route"]))
                stage = int(best["chain"].split()[0])
                release(stage, "Best complete route by smallest sample requirement and then stressed power",
                        size=estimates[stage]["needed"])
    else:
        lock, = committed
        chain = [int(x) for x in lock["chain"].split()]
        sizes = [int(x) for x in lock["sizes"].split()]
        assert sum(sizes) <= CONFIRM_LIMIT and len(chain) == len(sizes)
        assert all(not submitted(n) for n in CONFIRM if n not in chain)
        for n, size in zip(chain, sizes):
            if n in results:
                if results[n]["decision"] != CONFIRM[n][3]:
                    break
                continue
            if not submitted(n):
                key = CONFIRM[n][:2]
                if sides[key]["status"] == "Unresolved" and not sides[key]["possible_reentry"]:
                    release(n, "Selected route and qualifying previous anchor", size=size)
            break
    return [gates[n] for n in (*SCREENS, *CONFIRM)], route_status


def context(run):
    results = evidence()
    points, sides, focus = state(run, results)
    observed = observed_states()
    planned = designs(results)
    gates, routes = release_state(results, planned, sides, observed)
    return results, points, sides, focus, observed, gates, routes


def launch(run, n):
    with locked(OUT / ".release.lock"):
        batch.check_seal(OUT / "PROTOCOL.sha256")
        _, _, _, _, _, gates, options = context(run)
        gate, = (row for row in gates if row["stage"] == n)
        if not gate["release_pairs"]:
            raise RuntimeError(gate["reason"])
        if n in CONFIRM and not (OUT / "confirmation_route.tsv").exists():
            chosen, = (row for row in options if row["eligible"] and int(row["chain"].split()[0]) == n)
            write(OUT / "confirmation_route.tsv", [dict(chosen, chosen_utc=utc())])
        old, overlays = reference_p_mis_archive() if n == 21 else (None, ())
        directory = stage_dir(n)
        directory.mkdir(parents=True, exist_ok=True)
        write(directory / "release_gate.tsv", [gate])
        anchor = point(gate["parameter"], gate["coordinate"])
        assert anchor
        frozen = freeze(run, anchor, gate["side"], n, gate["phase"], gate["release_pairs"], archived=old, overlays=overlays)
        print(stage_tasks(frozen), flush=True)


def report(run, terminal=False):
    final = OUT / "FINAL.sha256"
    if final.exists():
        batch.check_seal(final)
        return
    results, points, sides, focus, observed, gates, routes = context(run)
    if terminal:
        assert all(x != "Pending" for x in observed.values())
        assert not any(row["release_pairs"] for row in gates)
        assert all(not submitted(n) or n in results for n in (*SCREENS, *CONFIRM))
    kept = [sides[key] for key in sorted(focus)]
    new = sum(row["status"] != "Unresolved" for row in kept)
    tables = {"endpoint_status.tsv": list(sides.values()), "requested_endpoints.tsv": kept,
              "tested_values.tsv": list(points.values()), "branch_decisions.tsv": union_rows(gates),
              "route_planning.tsv": routes,
              "screening_audit.tsv": union_rows([results[n] for n in SCREENS if n in results]),
              "precision_audit.tsv": union_rows([results[n] for n in CONFIRM if n in results]),
              "observed_status.tsv": [dict(coordinate=x, status=value) for x, value in observed.items()]}
    for filename, rows in tables.items():
        if rows:
            write(OUT / filename, rows)
    copyfile(PREVIOUS / "domain_audit.tsv", OUT / "domain_audit.tsv")
    charges = [r for folder in sorted((OUT / "stages").glob("*/")) for r in read(folder / "accounting.tsv")]
    worker = sum(float(row["red_core_hours"]) for row in charges)
    observed_cpu = read(OUT / "observed_accounting.tsv")
    collectors = read(OUT / "controller_accounting.tsv")
    extra = sum(float(row["cpu_core_hours"]) for row in (*observed_cpu, *collectors)
                if row["record_type"] != "TOTAL")
    write(OUT / "resources.tsv", [dict(
        screening_pairs=sum(int(r["tasks"]) for r in charges if r["phase"] == "Screening"),
        confirmation_pairs=sum(int(r["tasks"]) for r in charges if r["phase"] == "Confirmation"),
        verified=sum(int(r["verified"]) for r in charges),
        unresolved=sum(int(r["unresolved"]) for r in charges),
        unrun=sum(int(r["unrun"]) for r in charges),
        failed_array_tasks=sum(int(r["red_task_nonzero_exits"]) for r in charges),
        array_core_hours=worker, observed_and_collector_core_hours=extra, accounted_core_hours=worker+extra)])
    write(OUT / "progress.tsv", [dict(newly_confirmed=new, confirmed_of_original_17=10+new, still_unresolved=7-new,
          status="Closed" if terminal else "In progress", updated_utc=utc())])
    svg, _ = plot(list(sides.values()), list(points.values()), run.conf, OUT / "panel_a_data.tsv")
    (OUT / "endpoint_figure.svg").write_text(svg + "\n")
    cols = ("parameter", "side", "status", "supported", "excluded", "width")
    rows = "".join("<tr>" + "".join(f"<td>{escape(str(row[key]))}</td>" for key in cols) + "</tr>" for row in kept)
    links = " · ".join(f'<a href="{name}">{name}</a>' for name in (*tables, "progress.tsv", "resources.tsv",
                      "domain_audit.tsv", "model_execution.tsv") if (OUT / name).is_file())
    (OUT / "REPORT.html").write_text(
        '<!doctype html><html lang="en"><head><meta charset="utf-8"><title>V6 rotated endpoint anchors</title>'
        '<style>body{font:16px system-ui;max-width:82rem;margin:2rem auto}table{border-collapse:collapse}'
        'td,th{border-bottom:1px solid #ccc;padding:.5rem;text-align:left}svg{max-width:100%}</style></head><body>'
        f'<h1>V6 anchor rotation</h1><p>{new} directions were newly confirmed. '
        f'{10+new} of the original 17 remain confirmed. The conditional V6 scorer combines corrected visible counts, '
        'death classifications and chromosome counts under strict donor inheritance.</p>'
        '<p>Screening informs sample sizes only. Historical accepted fits stay tied to their anchors. V7 supplied '
        'planning context. The new independent block is disjoint from screening. The registered resolution is 0.02.</p>'
        f'{svg}<table><tr><th>Parameter</th><th>Side</th><th>Status</th><th>Retained</th><th>Excluded</th>'
        f'<th>Width</th></tr>{rows}</table><p>{links}</p></body></html>\n')
    if terminal:
        folder = Path(__file__).resolve().parent
        names = (Path(__file__).name, "v6_anchor_rotation_runtime.py", "v6_anchor.py", "v6_endpoint_route_fresh.py")
        write(OUT / "controller_code.tsv", [dict(module=name, sha256=digest(folder / name)) for name in names])
        parents = (OUT, OUT / "observed", *OUT.glob("stages/stage_*"))
        files = {p for source in parents for p in source.iterdir() if p.is_file()
                 and p.suffix in (".tsv", ".sha256", ".svg", ".html") and p != final}
        files.update(OUT.glob("observed/*/FREEZE.sha256"))
        files.update(OUT.glob("anchors/*/FREEZE.sha256"))
        batch.write_seal(final, files)
        batch.check_seal(final)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("register", "launch", "observed", "observe-submit",
                                         "pair", "control", "review", "close"))
    parser.add_argument("number", nargs="?", type=int, default=0)
    args = parser.parse_args()
    if args.mode == "pair":
        run_pair(args.number)
    elif args.mode == "control":
        collect(args.number)
    elif args.mode == "observed":
        prepare_observed(args.number)
    elif args.mode == "observe-submit":
        assert args.number in OBSERVED.values()
        batch.check_seal(OUT / "PROTOCOL.sha256")
        with locked(OUT / "observed" / ".submit.lock"):
            path = OUT / "observed" / f"job_{args.number}.tsv"
            if path.exists():
                print(read(path), flush=True)
                return
            intent = OUT / "observed" / f"intent_{args.number}.tsv"
            if intent.exists():
                raise RuntimeError("Reconcile the observed-job submission intent before retrying")
            write(intent, [dict(stage=args.number, utc=utc())])
            job = submit("observed", args.number)
            write(path, [dict(stage=args.number, job_id=job, utc=utc())])
            print(job, flush=True)
    else:
        run = Run(SOURCE)
        if args.mode == "register":
            register(run)
        else:
            batch.check_seal(OUT / "PROTOCOL.sha256")
            if args.mode == "launch":
                launch(run, args.number)
            else:
                report(run, terminal=args.mode == "close")


if __name__ == "__main__":
    main()

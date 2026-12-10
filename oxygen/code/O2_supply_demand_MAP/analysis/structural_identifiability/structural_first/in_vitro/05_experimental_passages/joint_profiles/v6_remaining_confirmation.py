"""Apply the registered conditional calibration plan to seven open V6 directions."""

import argparse
from html import escape
import math
import os
from pathlib import Path
from shutil import copyfile

import calibrate_bootstrap as batch
from scan import ARCHIVES, Run, cpu, digest, read, write
from v6_closure_confirmation import archive_spec, forecast, union_rows
from v6_confirm_endpoints import point_key
from v6_pair_array import locked
from v6_panel import Links, plot
import v6_precision_followup as previous
from v6_remaining_runtime import OUT, SEALED, stage_dir, freeze, stage_tasks, collect, run_pair, submit
from v6_sides import SOURCE, inventory
from v6_target_recovery import utc
from v6_targeted_confirmation import DOMAINS, hypothetical, relevant

MODULE = Path(__file__).name
NO, SMAX, WGD = ("n_O", "Lower"), ("buffer_smax", "Upper"), ("p_wgd", "Upper")
MU, KO, PBASE, GM = ("mu_hp", "Upper"), ("k_o_mis", "Upper"), ("p_mis_base", "Lower"), ("gamma_mu", "Upper")
# A stage may proceed directly when a previous independent direction held.
# Each tuple records direction, coordinate, new block size, prerequisite stage and decision.
PLAN = {
    1: ((NO, .41, 1400, 0, ""), (SMAX, .88, 1400, 0, ""), (WGD, .99, 1400, 0, "")),
    2: ((NO, .39, 3200, 1, "Retained"), (SMAX, .86, 1400, 1, "Excluded"),
        (WGD, .97, 1400, 1, "Excluded")),
    3: ((MU, .22, 1400, 0, ""),),
    4: ((MU, .24, 1400, 3, "Retained"),),
    5: ((MU, .26, 4600, 4, "Retained"),),
    6: ((KO, .27, 1400, 0, ""),),
    7: ((KO, .25, 1400, 6, "Excluded"),),
    8: ((PBASE, .81, 1400, 0, ""),),
    9: ((PBASE, .83, 1400, 8, "Excluded"), (PBASE, .80, 1400, 8, "Retained")),
    10: ((GM, .94, 1400, 0, ""),),
    11: ((GM, .93, 1400, 10, "Excluded"), (GM, .96, 1400, 10, "Retained")),
}
DIRECTIONS = {NO, SMAX, WGD, MU, KO, PBASE, GM}


def registered_prior(spec):
    packet = ARCHIVES / spec["packet"]
    candidate, = (r for r in read(packet.parents[1] / "precision_audit.tsv")
                  if point_key(r) == point_key(spec) and r["anchor"] == packet.name)
    assert candidate["decision"] == "Inconclusive" and int(candidate["pooled_total"]) == 1599
    return candidate


def snapshot(run):
    points = {point_key(p): p for p in read(SEALED / "tested_values.tsv")}
    audits = []
    for number in PLAN:
        for record in read(stage_dir(number) / "anchor_results.tsv"):
            audits.append(record)
            points[point_key(record)] = dict(
                parameter=record["parameter"], value=record["value"], coordinate=record["coordinate"],
                decision=record["decision"], source="RED remaining-direction paired calibration",
                packet=str((OUT / "anchors" / record["anchor"]).relative_to(ARCHIVES)),
                reason=f'{record["pooled_decision"]} pooled and {record["fresh_decision"]} fresh at '
                       f'{record["pooled_total"]} frozen pairs')
    sides = {(r["parameter"], r["side"]): r for r in inventory(run, list(points.values()))}
    return sides, points, audits


HARD_SOURCES = {
    ("p_mis_base", .81): ("f05679ec3eec3cf03bee53c5db16aec1e900745d638682b6f845311bcc8b3de8", "v6_39_1_2"),
    ("p_mis_base", .83): ("d8aaa718d05090d8d4bf1697386ea48138232727a3e21f4cc4d14b53fa35f4f5", "v6_47_9_2"),
    ("p_mis_base", .80): ("f497b1833c54cd6ce2bb513ba7c91bfd9000c2ebcf447963f4a7a93ad5c43c55", "v6_47_1_2"),
    ("gamma_mu", .94): ("0cf86f698a1d9bc5aa118a2a2429d948b1004fae6b03bc060b09e50ddd9bcce0", "v6_46_13_1"),
    ("gamma_mu", .93): ("a7f42f32f2f8d25900a8f0245e3fe17dab2ff681541a7b44ce10b705cf114df9", "v6_31_11_1"),
    ("gamma_mu", .96): ("fe01f9e122bc73982384cca128fd2bd75e271c35a6cfe054558b9e70703cf98a", "v6_44_7_2"),
}


def hard_case_replay(run, spec, side):
    name, value, source = spec["parameter"], float(spec["value"]), ARCHIVES / spec["packet"]
    expected_seal, expected_attempt = HARD_SOURCES[name, round(float(spec["coordinate"]), 2)]
    assert digest(source / "FREEZE.sha256") == expected_seal
    audit = previous.audit_observed(source, run, name, value)
    fixed = run.conf.constraints(name, value)
    floor, qualified = previous.review_arm(run, read(source / "observed/attempts.tsv"), fixed)
    assert floor and len(qualified) >= 2
    a, b = qualified[:2]
    assert a["attempt"] == expected_attempt
    x = run.conf.vector(a)
    generator, = read(source / "generator_vectors.tsv")
    observed, = read(source / "anchors.tsv")
    replay = run.model.score(run.conf.unmap(x)[0])
    active = [i for i in range(len(x)) if i not in fixed]
    separation = max(abs(run.start(a)[i] - run.start(b)[i]) for i in active)
    vector_error = max(abs(x - run.conf.vector(generator)))
    sigma_error = abs(float(replay["sigma"]) - float(observed["frozen_log_count_scale"]))
    score_error = abs(float(replay["loss"]) - float(observed["observed_restricted_J"]))
    assert separation > 1e-4 and vector_error == 0 and sigma_error < 1e-7 and score_error < 2e-7
    return dict(audit, coordinate=spec["coordinate"], registered_source=spec["packet"],
                qualified_first=a["attempt"], qualified_second=b["attempt"], start_separation=separation,
                signed_loss_difference=float(b["loss"]) - float(a["loss"]), vector_error=vector_error,
                frozen_count_scale_error=sigma_error, score_replay_error=score_error,
                possible_reentry=side["possible_reentry"], sample_component="Connected to joint estimate")


def evaluate(run, number, sides, points, audits):
    results = {(int(r["stage"]), r["parameter"], r["side"]): r["decision"] for r in audits}
    proposals, gates = [], []
    for i, (direction, coord, fresh, predecessor, trigger) in enumerate(PLAN[number], 1):
        name, side = direction
        state = sides[direction]
        decision = results.get((predecessor, name, side), "")
        gate = dict(stage=number, parameter=name, side=side, coordinate=coord, requested_fresh=fresh,
                    trigger_stage=predecessor, required_decision=trigger, actual_decision=decision,
                    release=False, reason="")
        gates.append(gate)
        if predecessor and trigger != decision:
            gate["reason"] = "Required earlier anchor decision was not obtained"
            continue
        if not relevant(run, state, coord):
            gate["reason"] = "Direction already resolved or anchor outside the active bracket"
            continue
        if direction == GM and coord == .96 and state["possible_reentry"]:
            gate["reason"] = "An excluded inner point and retained outer point interrupt this continuation"
            continue
        spec = archive_spec(points, direction, coord)
        gate["registered_value"] = spec["value"]
        gate["packet"] = spec["packet"]
        old = None
        if fresh > 1400:
            old = registered_prior(spec)
            projections = forecast(old, fresh)
            gate.update(projections)
            verdict = projections["pooled_decision"]
            # Both extensions target exclusion at a specified interior anchor.
            if (verdict != "Excluded" or verdict != projections["fresh_decision"]
                    or not hypothetical(run, sides, points, spec)[verdict][0]):
                gate["reason"] = "Conservative pooled and fresh exclusion or endpoint closure was not predicted"
                continue
        if direction in (PBASE, GM):
            try:
                info = hard_case_replay(run, spec, state)
            except (AssertionError, ValueError, FileNotFoundError) as exc:
                gate["reason"] = f"Frozen observed packet failed replay: {type(exc).__name__} {str(exc)}"
                continue
            write(OUT / "hard_case_replays" / f"stage_{number:02d}_{i}.tsv", [info])
        proposals.append((spec, i, fresh, old))
        gate.update(release=True, reason="Registered conditions and current bracket passed")
    return proposals, gates


def freeze_protocol():
    batch.check_seal(SEALED / "FINAL.sha256")
    batch.check_seal(SOURCE / "SHA256SUMS")
    prior, = read(SEALED / "progress.tsv")
    assert int(prior["confirmed_of_original_17"]) == 10 and int(prior["still_unresolved"]) == 7
    open_sides = {(r["parameter"], r["side"]) for r in read(SEALED / "endpoint_status.tsv")
                  if r["status"] == "Unresolved"}
    assert open_sides == DIRECTIONS
    domain_rows = read(SEALED / "domain_audit.tsv")
    assert {(r["parameter"], r["domain_side"], float(r["value"])) for r in domain_rows} == {
        (name, s, v) for name, (s, v) in DOMAINS.items()}
    assert all(r["status"] == "Verified" for r in domain_rows)
    copyfile(SEALED / "domain_audit.tsv", OUT / "domain_audit.tsv")
    points = {point_key(r): r for r in read(SEALED / "tested_values.tsv")}
    protocol = []
    for number, choices in PLAN.items():
        for direction, coord, fresh, predecessor, required in choices:
            spec = archive_spec(points, direction, coord)
            protocol.append(dict(stage=number, parameter=direction[0], side=direction[1], coordinate=coord,
                                 registered_value=spec["value"], source=spec["packet"],
                                 inherited_count=1599 if fresh > 1400 else 199, new_pairs=fresh,
                                 trigger_stage=predecessor, trigger_decision=required))
    write(OUT / "protocol.tsv", protocol)
    write(OUT / "source_receipt.tsv", [dict(archive=SEALED.name, sha256=digest(SEALED / "FINAL.sha256"),
                                            contract="Corrected visible counts, death classifications and chromosome counts",
                                            initial_condition="Strict donor inheritance")])
    batch.write_seal(OUT / "PROTOCOL.sha256", [OUT / f for f in
                     ("protocol.tsv", "source_receipt.tsv", "domain_audit.tsv", "controller_code.tsv")])


def verify_code():
    directory = Path(__file__).resolve().parent
    receipt = read(OUT / "controller_code.tsv")
    assert receipt and all(digest(directory / r["module"]) == r["sha256"] for r in receipt)
    batch.check_seal(OUT / "PROTOCOL.sha256")


def active_rows(sides, audits, decisions):
    old = {(r["parameter"], r["side"]): r for r in read(SEALED / "endpoint_status.tsv")}
    assert len(sides) == len(old) == 28
    rows = []
    for key, side in sides.items():
        assert old[key]["domain_bound"] == str(side["domain_bound"]) or float(old[key]["domain_bound"]) == float(side["domain_bound"])
        if key not in DIRECTIONS:
            assert side["status"] == old[key]["status"]
            continue
        relevant_results = [r for r in audits if (r["parameter"], r["side"]) == key]
        checks = [r for r in decisions if (r["parameter"], r["side"]) == key]
        summary = ", ".join(f'{float(r["value"]):.12g} {r["decision"]} ({r["pooled_total"]})'
                            for r in relevant_results)
        if side["status"] != "Unresolved":
            reason = side["status"]
        elif side["excluded"]:
            reason = "Retained-to-excluded width exceeds 0.02 on the registered scale"
        else:
            reason = "No calibrated exclusion or retained exact upper face"
        rows.append(dict(side, decisions=summary, disposition=reason,
                         last_screening=checks[-1]["reason"] if checks else "Pending"))
    return rows


def report(run, number, terminal):
    sides, points, audits = snapshot(run)
    gates = [r for p in sorted(OUT.glob("gates/stage_*.tsv")) for r in read(p)]
    rows = active_rows(sides, audits, gates)
    assert len(rows) == 7
    count = sum(r["status"] != "Unresolved" for r in rows)
    write(OUT / "endpoint_status.tsv", list(sides.values()))
    write(OUT / "tested_values.tsv", list(points.values()))
    write(OUT / "requested_endpoints.tsv", rows)
    write(OUT / "branch_decisions.tsv", union_rows(gates))
    write(OUT / "precision_audit.tsv", union_rows(audits))
    stages = [r for p in sorted(OUT.glob("stages/*/accounting.tsv")) for r in read(p)]
    scheduled = [r for p in sorted(OUT.glob("stages/*/submission.tsv")) for r in read(p)]
    allocation = sum(int(r["tasks"]) for r in scheduled)
    ctrl = sum(float(r["cpu_seconds"]) for p in OUT.glob("controller_cpu_*.tsv") for r in read(p)) / 3600
    workers = sum(float(r["red_core_hours"]) for r in stages)
    write(OUT / "resources.tsv", [dict(submitted_new_pairs=allocation,
          collected_new_pairs=sum(int(r["tasks"]) for r in stages),
          verified_new_pairs=sum(int(r["verified"]) for r in stages),
          unresolved_new_pairs=sum(int(r["unresolved"]) for r in stages),
          unrun_new_pairs=sum(int(r["unrun"]) for r in stages),
          red_failed_array_tasks=sum(int(r["red_task_nonzero_exits"]) for r in stages),
          pair_red_core_hours=workers, controller_process_core_hours=ctrl, accounted_core_hours=workers+ctrl)])
    write(OUT / "progress.tsv", [dict(stage=number, newly_confirmed=count, confirmed_of_original_17=10+count,
          still_unresolved=7-count, status="Closed" if terminal else "In progress", updated_utc=utc())])
    svg, table = plot(list(sides.values()), list(points.values()), run.conf, OUT / "panel_a_data.tsv")
    (OUT / "endpoint_figure.svg").write_text(svg+"\n")
    fields = ("parameter", "side", "status", "supported", "excluded", "width", "decisions", "disposition")
    body = "".join("<tr>" + "".join(f"<td>{escape(str(r[k]))}</td>" for k in fields) + "</tr>" for r in rows)
    links = {"protocol.tsv": "Frozen protocol", "branch_decisions.tsv": "Branch decisions",
             "endpoint_status.tsv": "All endpoint directions", "precision_audit.tsv": "Tail bounds",
             "domain_audit.tsv": "Fixed domains", "resources.tsv": "CPU accounting"}
    html = ('<!doctype html><html lang="en"><head><meta charset="utf-8"><title>Remaining V6 endpoint directions'
            '</title><style>body{font:16px system-ui;max-width:80rem;margin:2rem auto}table{border-collapse:collapse}'
            'td,th{padding:.45rem;text-align:left;border-bottom:1px solid #ccc}svg{max-width:100%}</style></head>'
            '<body><h1>Remaining three-readout endpoint directions</h1>'
            f'<p>{count} of seven directions reached the registered criterion in this release. '
            f'{10+count} of the original 17 directions are confirmed. The joint score combines corrected visible '
            'counts, measured death classifications and chromosome histograms under strict donor inheritance.</p>'
            '<p>Each anchor requires agreement across pooled 95% and fresh-block 97.5% Monte Carlo bounds at 0.05. '
            'An unresolved or unrun pair contributes to the conservative upper bound. A statistical bracket has '
            'width at most 0.02 on the registered scale within the sampled component around the joint estimate. '
            'Support reaching a fixed domain face has a separate designation.</p>'+svg+
            '<table><tr><th>Mechanism</th><th>Joint estimate</th><th>Lower</th><th>Upper</th></tr>'+table+
            '</table><h2>Seven directions</h2><table><tr><th>Mechanism</th><th>Side</th><th>Status</th>'
            '<th>Retained</th><th>Excluded</th><th>Scaled width</th><th>Current calibrations</th><th>Evidence</th>'
            '</tr>'+body+'</table><p>'+' · '.join(f'<a href="{p}">{t}</a>' for p,t in links.items() if (OUT / p).is_file())+
            '</p></body></html>\n')
    collector = Links()
    collector.feed(html)
    assert all((OUT / p).is_file() for p in collector.hrefs)
    (OUT / "REPORT.html").write_text(html)
    if terminal:
        files = {p for directory in (OUT, *OUT.glob("stages/stage_*"), OUT / "gates", OUT / "hard_case_replays")
                 if directory.exists() for p in directory.iterdir() if p.is_file()
                 and p.suffix in (".tsv", ".html", ".svg", ".sha256") and p.name != "FINAL.sha256"}
        files.update(OUT.glob("anchors/*/FREEZE.sha256"))
        batch.write_seal(OUT / "FINAL.sha256", files)
        batch.check_seal(OUT / "FINAL.sha256")


def control(number, job=""):
    assert number in (0, *PLAN)
    started = cpu()
    with locked(OUT / ".controller.lock"):
        verify_code()
        if (OUT / "FINAL.sha256").exists():
            batch.check_seal(OUT / "FINAL.sha256")
            return
        run = Run(SOURCE)
        receipt = OUT / f"controller_cpu_{number:02d}.tsv"
        if receipt.exists():
            previous_end, = read(receipt)
            progress = read(OUT / "progress.tsv")
            if not progress or int(progress[0]["stage"]) <= number:
                report(run, number, int(previous_end["next_stage"]) == 0)
            return
        if number:
            charge = collect(number)
            if not charge["quality_pass"]:
                write(OUT / "hold.tsv", [dict(stage=number, reason="RED pair receipt quality gate failed")])
        else:
            baseline, = read(SOURCE / "baseline.tsv")
            assert abs(float(baseline["selected_loss"]) - run.model.score(run.conf.unmap(run.baseline_x())[0])["loss"]) < 1e-7
            assert (run.model.contract, run.model.n, len(run.model.dead), int(run.model.kary.sum())) == ("J", 225, 195, 104)
        sides, points, audits = snapshot(run)
        following = 0
        if not (OUT / "hold.tsv").exists():
            for stage in range(number + 1, 12):
                proposals, gates = evaluate(run, stage, sides, points, audits)
                write(OUT / "gates" / f"stage_{stage:02d}.tsv", union_rows(gates))
                if proposals:
                    prepared = [freeze(run, spec, stage, i, n, info) for spec,i,n,info in proposals]
                    assert all(prepared)
                    stage_tasks(prepared, stage, job)
                    following = stage
                    break
        write(receipt, [dict(stage=number, job_id=job or "RED receipt collection", next_stage=following,
                             cpu_seconds=cpu()-started)])
        report(run, number, not following)


def launch():
    (OUT / "logs").mkdir(parents=True, exist_ok=True)
    with locked(OUT / ".controller.lock"):
        if read(OUT / "controller_launch.tsv"):
            verify_code()
            return
        directory = Path(__file__).resolve().parent
        names = set(previous.CODE_FILES) | {MODULE, "v6_remaining_runtime.py", "v6_closure_confirmation.py",
                "v6_closure_recovery.py", "v6_targeted_confirmation.py", "v6_target_recovery.py"}
        write(OUT / "controller_code.tsv", [dict(module=n, sha256=digest(directory / n)) for n in sorted(names)])
        freeze_protocol()
        intent = OUT / "controller_launch_intent.tsv"
        if intent.exists():
            raise RuntimeError("Reconcile the recorded controller launch before issuing another job")
        write(intent, [dict(stage=0, utc=utc())])
        job = submit(MODULE, "control", 0)
        write(OUT / "controller_launch.tsv", [dict(job_id=job, submitted_utc=utc())])
        print(f"Submitted RED controller {job}.", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode", choices=("launch", "control", "receipt-control", "pair"))
    cli.add_argument("number", type=int, nargs="?", default=0)
    args = cli.parse_args()
    if args.mode == "launch":
        launch()
    elif args.mode == "pair":
        run_pair(args.number)
    elif args.mode == "control":
        control(args.number, os.environ["SLURM_JOB_ID"])
    else:
        control(args.number)

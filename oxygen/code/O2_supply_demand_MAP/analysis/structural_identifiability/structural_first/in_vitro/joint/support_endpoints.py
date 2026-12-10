"""Track the 28 endpoint directions and schedule further calibration probes."""

import argparse
import fcntl
from pathlib import Path

from records import read, write
from support_bootstrap import (
    execute,
    load_vector,
    open_culture,
    prepare_anchor,
    summary,
    wave_gate,
    WAVE,
    TOTAL,
)

RESOLUTION = 0.02
TOL = 1e-8
PRIORITY = (
    "p_misseg",
    "buffer_beta",
    "lam_max",
    "buffer_smax",
    "p_mis_base",
    "k_o_mis",
    "n_O",
    "p_wgd",
    "alpha_o2",
    "buffer_n_exp",
    "gamma_growth",
    "mu_hp",
    "gamma_mu",
    "O2_crit",
)


def native(model, center, name, coordinate):
    index = model.par.indices[name]
    x = center.copy()
    x[index] = coordinate
    return float(model.par.unpack(x)[0][model.par.slots[index]])


def evidence(run):
    points = []
    for path in sorted((run / "anchors").glob("*/calibration.tsv")):
        (row,) = read(path)
        if int(row["processed"]):
            points.append(row)
    for path in sorted((run / "anchors").glob("*/observed_failure.tsv")):
        points.extend(read(path))
    return points


def direction(model, name, center, grid, points, lower):
    cx = float(center[model.par.indices[name]])
    bx, sign = (0.0, -1) if lower else (1.0, 1)

    def outward(v):
        return sign * (v - cx) > TOL

    ordered = sorted(
        (p for p in points if p["parameter"] == name and outward(float(p["coordinate"]))),
        key=lambda p: abs(float(p["coordinate"]) - cx),
    )
    observed = [p for p in grid if p["parameter"] == name and outward(float(p["normalized"]))]
    supply = [float(p["normalized"]) for p in observed if p["status"] == "supply excluded"]
    supply_edge = min(supply, key=lambda x: abs(x - cx)) if supply else None
    tested = [float(p["coordinate"]) for p in ordered]
    retained, excluded = cx, None
    undecided, reentry = [], []
    for p in ordered:
        x = float(p["coordinate"])
        decision = p["decision"]
        if decision == "Excluded" and excluded is None:
            excluded = x
        elif decision == "Retained":
            if excluded is None:
                retained = x
            else:
                reentry.append(x)
        elif decision not in ("Excluded", "Retained"):
            undecided.append(x)
    far = excluded if excluded is not None else bx
    if supply_edge is not None and abs(supply_edge - cx) < abs(far - cx):
        far = supply_edge
    width = abs(retained - excluded) if excluded is not None else None
    candidate = None
    if abs(cx - bx) <= TOL:
        status, reason = "Fitted domain boundary", "Estimate is on the declared domain face"
    elif abs(retained - bx) <= TOL:
        status, reason = (
            "Supported to domain boundary",
            "Domain value retained by pointwise calibration",
        )
    elif width is not None and width <= RESOLUTION + TOL:
        status, reason = (
            "Statistical endpoint bracket",
            "Retained and excluded points within target resolution",
        )
    else:
        status, reason = "Unresolved", "Registered search resolution exhausted"
        inner = [x for x in undecided if min(retained, far) - TOL <= x <= max(retained, far) + TOL]
        valid = [
            r
            for r in observed
            if r["status"] == "verified"
            and sign * (float(r["normalized"]) - retained) > TOL
            and sign * (far - float(r["normalized"])) >= -TOL
            and all(abs(float(r["normalized"]) - p) > TOL for p in tested)
        ]
        if len(inner) >= 3:
            reason = "An undecided probe and both flanks remain open at current precision"
        elif excluded is None and valid:
            # The observed rise orders probes. Statistical decisions come from simulation.
            candidate = float(min(valid, key=lambda r: abs(float(r["rise"]) - 5.0))["normalized"])
        else:
            marks = sorted({retained, far, *inner})
            if len(marks) > 1:
                left, right = max(zip(marks, marks[1:]), key=lambda r: r[1] - r[0])
                if right - left > RESOLUTION / 2 + TOL:
                    candidate = (left + right) / 2
        if candidate is not None:
            reason = "Candidate for the next batch"
    return dict(
        parameter=name,
        side="Lower" if lower else "Upper",
        estimate=native(model, center, name, cx),
        estimate_coordinate=cx,
        domain=native(model, center, name, bx),
        retained=native(model, center, name, retained),
        retained_coordinate=retained,
        excluded="" if excluded is None else native(model, center, name, excluded),
        excluded_coordinate="" if excluded is None else excluded,
        width="" if width is None else width,
        status=status,
        supply_excluded="" if supply_edge is None else native(model, center, name, supply_edge),
        undecided=" ".join(f"{native(model,center,name,x):.9g}" for x in undecided),
        later_retained=" ".join(f"{native(model,center,name,x):.9g}" for x in reentry),
        candidate="" if candidate is None else candidate,
        probes=len(ordered),
        reason=reason,
    )


def inventory(source, run):
    model = open_culture(source)
    center = load_vector(model, source / "F16_w1/baseline/best.tsv")
    points = evidence(run)
    grid = read(source / "F16_w1/profile_summary.tsv")
    sides = [
        direction(model, key, center, grid, points, side)
        for key in model.par.names[:14]
        for side in (True, False)
    ]
    write(run / "endpoint_status.tsv", sides)
    if points:
        fields = list(dict.fromkeys(k for r in points for k in r))
        write(run / "tested_values.tsv", [{k: r.get(k, "") for k in fields} for r in points])
    return model, center, sides, grid


def queue(sides):
    options = sorted(
        [s for s in sides if s["candidate"] != ""],
        key=lambda s: (s["probes"], PRIORITY.index(s["parameter"]), s["side"]),
    )
    picked = []
    for p in options:
        if not any(p["parameter"] == q["parameter"] for q in picked):
            picked.append(p)
        if len(picked) == 4:
            break
    return picked


def run_batch(source, run, batch):
    folder = run / "batches" / f"batch_{batch:03d}"
    manifest = folder / "anchor_manifest.tsv"
    model, center, sides, grid = inventory(source, run)
    if manifest.exists():
        entries = read(manifest)
    else:
        entries = []
        for i, p in enumerate(queue(sides), 1):
            name, coord = p["parameter"], float(p["candidate"])
            original = [
                r
                for r in grid
                if r["parameter"] == name
                and r["status"] == "verified"
                and abs(float(r["normalized"]) - coord) < TOL
            ]
            value = float(original[0]["value"]) if original else native(model, center, name, coord)
            entries.append(
                dict(
                    anchor=f"b{batch:03d}_{i}_{name}",
                    parameter=name,
                    coordinate=coord,
                    fixed_value=value,
                    side=p["side"],
                )
            )
        if not entries:
            return "done"
        write(manifest, entries)
    anchors = []
    for row in entries:
        a = run / "anchors" / row["anchor"]
        failure = a / "observed_failure.tsv"
        name, c, v = row["parameter"], float(row["coordinate"]), float(row["fixed_value"])
        if failure.exists():
            continue
        if not (a / "design.tsv").exists() and not prepare_anchor(model, source, a, name, v, c):
            write(
                failure,
                [
                    dict(
                        anchor=a.name,
                        parameter=name,
                        coordinate=c,
                        fixed_value=v,
                        decision="Observed fit unresolved",
                        reason="No reproduced restricted floor",
                    )
                ],
            )
            continue
        anchors.append(a)
    if anchors:
        execute(source, anchors, WAVE, 28)
        passed = wave_gate(anchors, folder / "first_wave_gate.tsv")
        if passed:
            execute(source, anchors, TOTAL, 28)
        else:
            receipts = read(folder / "first_wave_gate.tsv")
            subset = [a for a, r in zip(anchors, receipts) if r["passed"] == "True"]
            stopped_cost = sum(summary(a)["core_hours"] for a in anchors if a not in subset)
            projection = sum(
                float(r["projected_core_hours"]) for r in receipts if r["passed"] == "True"
            )
            if subset and stopped_cost + projection <= 28:
                execute(source, subset, TOTAL, 28 - stopped_cost)
        write(folder / "results.tsv", [summary(a) for a in anchors])
    inventory(source, run)
    return "complete"


def advance(source, run, html=None):
    def refresh_report():
        if html is not None:
            from support_report import render

            render(source, run, html)

    with (run / "endpoint_controller.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        gate_file = run / "first_wave_gate.tsv"
        gate = read(gate_file)
        first = [run / "anchors" / row["anchor"] for row in gate]
        recovery = run / "solver_recovery_cpu.tsv"
        prior_spend = sum(float(r["uncredited_seconds"]) for r in read(recovery)) / 3600 if recovery.exists() else 0
        if not all(row["batch_passed"] == "True" for row in gate):
            from support_recovery import recover_gate

            original_gate = run / "first_wave_before_recovery.tsv"
            if not original_gate.exists():
                write(original_gate, gate)
            recover_gate(source, first, gate)
            wave_gate(first, gate_file, 28-prior_spend)
            gate = read(gate_file)
        released = [a for a, row in zip(first, gate) if row["passed"] == "True"]
        if not released:
            inventory(source, run)
            refresh_report()
            print("No initial anchor passed its preregistered release gate", flush=True)
            return
        if any(int(summary(a)["processed"]) < TOTAL and int(summary(a)["unresolved"]) < 10 for a in released):
            stopped = prior_spend + sum(summary(a)["core_hours"] for a in first if a not in released)
            projected = sum(
                float(row["projected_core_hours"]) for row in gate if row["passed"] == "True"
            )
            if stopped + projected > 28:
                inventory(source, run)
                refresh_report()
                print("The first batch cannot release within its measured cost ceiling", flush=True)
                return
            execute(source, released, TOTAL, 28 - stopped)
            write(run / "anchor_results.tsv", [summary(a) for a in first])
        inventory(source, run)
        refresh_report()
        batch = 2
        while True:
            result = run / "batches" / f"batch_{batch:03d}" / "complete.tsv"
            if not result.exists():
                state = run_batch(source, run, batch)
                if state == "done":
                    break
                write(result, [dict(batch=batch, status=state)])
                refresh_report()
                print("Endpoint batch", batch, state, flush=True)
            batch += 1
        write(
            run / "endpoint_search_complete.tsv",
            [dict(batches=batch - 1, status="Registered endpoint search finished")],
        )
        refresh_report()


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("source", type=Path)
    ap.add_argument("run", type=Path)
    command = ap.add_mutually_exclusive_group()
    command.add_argument("--batch", type=int)
    command.add_argument("--advance", action="store_true")
    ap.add_argument("--html", type=Path)
    args = ap.parse_args()
    source, run = args.source.resolve(), args.run.resolve()
    if args.advance:
        if not (run / "anchor_results.tsv").is_file():
            ap.error("The initial calibration must finish before endpoint continuation")
        advance(source, run, args.html.resolve() if args.html else None)
    elif args.batch is None:
        inventory(source, run)
    else:
        if not (run / "anchor_results.tsv").exists():
            ap.error(
                "The first batch must finish and be recorded before dispatching endpoint batches"
            )
        print(run_batch(source, run, args.batch))

"""Recover and refine the 17 unresolved V6 three-readout endpoints on RED."""

import argparse
import collections
import os
import re
import resource
import shlex
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from shutil import copyfile

import calibrate_bootstrap as batch
from endpoint_zero_review import assess
from scan import ARCHIVES, ROOT, Run, cpu, digest, read, write
from seal_endpoint_release import check_bounds
from v6_anchor import prepare, seeds
from v6_pair_array import audit_archived, execute, locked, pair_dir
from v6_panel import plot
from v6_sides import RESOLUTION, SECOND, SOURCE, inventory, registered_value

ORIGINAL = ARCHIVES / "20261124_joint_support_v6_01"
OUT = ARCHIVES / "20261204_v6_endpoint_confirmation_01"
SLURM = Path("/cm/shared/apps/slurm/current/bin")
SOURCE_MODULES = ("v6_confirm_endpoints.py", "v6_pair_array.py")


def scheduler(command, *args):
    return subprocess.check_output([str(SLURM / command), *args], text=True).strip()


def point_key(row):
    return row["parameter"], round(float(row["coordinate"]), 12)


def previous_directions():
    return {(r["parameter"], r["side"]): r for r in read(ORIGINAL / "endpoint_status.tsv")}


def summarize(rows, points, run, round_number, final=False):
    assert len(rows) == 28 and len(previous_directions()) == 28
    original = previous_directions()
    received = {(r["parameter"], r["side"]): r for r in rows}
    requested = [k for k, r in original.items() if r["status"] == "Unresolved"]
    assert len(requested) == 17
    for k in original.keys() - set(requested):
        assert original[k]["status"] == received[k]["status"]
    resolved = sum(received[k]["status"] != "Unresolved" for k in requested)
    write(OUT / "endpoint_status.tsv", rows)
    write(OUT / "tested_values.tsv", points)
    write(OUT / "requested_endpoints.tsv", [
        dict(received[k], original_status=original[k]["status"], original_width=original[k]["width"])
        for k in requested
    ])
    write(OUT / "progress.tsv", [dict(round=round_number, confirmed=resolved, open=17 - resolved,
          status="Complete" if final and resolved == 17 else "Search exhausted" if final else "In progress")])
    svg, table = plot(rows, points, run.conf, OUT / "panel_a_data.tsv")
    (OUT / "endpoint_figure.svg").write_text(svg + "\n")
    document = (
        '<!doctype html><html lang="en"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width"><title>V6 three-readout endpoints</title>'
        '<style>body{font-family:system-ui,sans-serif;max-width:74rem;margin:2rem auto;padding:1rem;color:#172f43}'
        'table{border-collapse:collapse;width:100%}td,th{padding:.5rem;border-bottom:1px solid #cad4d9;text-align:left}'
        'small{display:block}svg{width:100%;height:auto}</style></head><body>'
        '<h1>V6 three-readout endpoint confirmation</h1>'
        f'<p>{resolved} of the 17 originally open endpoints meet the confirmation criteria.</p>'
        '<p>Corrected visible counts, death classifications and chromosome histograms under strict donor '
        'inheritance. Each anchor uses 199 frozen pairs and a pointwise five-percent bootstrap decision. '
        'An endpoint bracket spans at most 0.02 of the registered fitting scale.</p>'
        f'{svg}<table><thead><tr><th>Mechanism</th><th>Joint estimate</th><th>Lower side</th><th>Upper side</th>'
        f'</tr></thead><tbody>{table}</tbody></table>'
        '<p><a href="endpoint_status.tsv">Endpoint evidence</a> · '
        '<a href="tested_values.tsv">Tested points</a> · '
        '<a href="round_totals.tsv">RED and CPU accounting</a></p></body></html>\n'
    )
    (OUT / "REPORT.html").write_text(document)


def historical():
    by_point = {}
    for path in sorted(ORIGINAL.glob("batch_*/slot_*/anchors.tsv")) + sorted(SECOND.glob("anchor_*/anchors.tsv")):
        anchor, = read(path)
        found = path.parent
        point = (anchor["parameter"], float(anchor["fixed_value"]))
        assert point not in by_point
        by_point[point] = found
    return by_point


def result_index(anchor, name):
    items = batch.read_pairs(anchor, name)
    result = {int(r["replicate"]): r for r in items}
    assert len(result) == len(items)
    return result


def resumable(directory, record):
    if record is None:
        return True
    if record["status"] == "verified":
        return False
    logs = read(directory / "dispatches.tsv")
    attempts = {r["attempt"] for r in logs}
    endpoints = read(directory / "refit_endpoints.tsv")
    if any(r["solver_message"] == "CPU allocation exhausted during optimization" for r in endpoints):
        return True
    if attempts - {r["attempt"] for r in endpoints}:
        return True
    for arm, letter in (("restricted", "r"), ("unrestricted", "u")):
        if int(record[arm + "_qualified_starts"]) < 2 or record["nested"] == "False":
            expected = {f'{record["seed"]}_{letter}_{start}' for start in ("main_1", "main_2", "reserve_1")}
            if expected - attempts:
                return True
    return False


def could_change(anchor, observed, records):
    passed = [r for r in records.values() if r["status"] == "verified"]
    k = sum(float(r["statistic"]) >= observed for r in passed)
    unknown = batch.B - len(passed)
    for successes in (k, k + unknown):
        limits = batch.tail_summary(successes, 0)
        if (max(limits["tail_upper_add_one"], limits["monte_carlo_95_upper"]) < .05 or
                min(limits["tail_lower_add_one"], limits["monte_carlo_95_lower"]) > .05):
            return True
    return False


def eligible_prior(rows, points):
    """Reopen only archived draws that can change a still open side."""
    catalog = historical()
    candidates = []
    for side in rows:
        if side["status"] != "Unresolved":
            continue
        values = {round(float(x), 12) for x in side["unresolved_points"].split()}
        for point in points:
            if point["parameter"] != side["parameter"] or round(float(point["value"]), 12) not in values:
                continue
            if ("batch_" not in point["packet"] and not point["packet"].startswith(SECOND.name)) or point["decision"] != "Inconclusive":
                continue
            original = catalog.get((point["parameter"], float(point["value"])))
            if original is None:
                continue
            obs, = read(original / "anchors.tsv")
            records = result_index(original, point["parameter"])
            missing = set(range(1, batch.B + 1)) - records.keys()
            if not missing and not could_change(original, float(obs["observed_statistic"]), records):
                continue
            recover = {j for j, r in records.items()
                       if resumable(pair_dir(original, point["parameter"], j), r)}
            if missing or recover:
                candidates.append((point, side, original, records, missing, recover))
    assert sum(len(r[4]) for r in candidates) == 1914
    assert sum(bool(r[4]) for r in candidates) == 11
    return candidates


def prior_anchor(round_dir, slot, entry):
    point, side, original, records, missing, recover = entry
    name = point["parameter"]
    label = f"{name}_{side['side'].lower()}_frozen_{slot:02d}"
    dest = round_dir / "anchors" / label
    dest.mkdir(parents=True)
    batch.check_seal(original / "FREEZE.sha256")
    for _, filename in batch.seal(original / "FREEZE.sha256"):
        path = dest / filename
        path.parent.mkdir(parents=True, exist_ok=True)
        copyfile(original / filename, path)
    frozen = read(dest / "seed_manifest.tsv")
    recovered_rows = []
    for j, record in sorted(records.items()):
        batch.pair_receipt(original, record)
        recovered_rows.append(record)
    write(dest / "prior_pairs.tsv", recovered_rows)
    batch.write_seal(dest / "FREEZE.sha256", list(dest.rglob("*.tsv")))
    tasks = []
    for j in [*sorted(recover), *sorted(missing)]:
        source = pair_dir(original, name, j)
        sample = source / "observations.tsv"
        tasks.append(dict(anchor=label, replicate=j, seed=frozen[j-1]["seed"],
                          mode="Recover frozen observations" if sample.exists() else "Unrun frozen seed",
                          previous_sample=str(source.relative_to(ARCHIVES)) if sample.exists() else "",
                          observations_file_sha256=digest(sample) if sample.exists() else ""))
    return dict(anchor=label, parameter=name, side=side["side"], value=point["value"],
                coordinate=point["coordinate"], inherited_from=str(original.relative_to(ARCHIVES)),
                input_sha256=digest(dest / "FREEZE.sha256"), denominator=batch.B, planned=len(tasks),
                reused_verified=sum(r["status"] == "verified" for r in records.values()), status="Ready"), tasks


def near_vectors(name, run):
    items = [*historical().values(), *OUT.glob("rounds/*/anchors/*")]
    records = []
    for folder in items:
        vector = folder / "generator_vectors.tsv"
        anchor = read(folder / "anchors.tsv")
        if anchor and anchor[0]["parameter"] == name and vector.is_file():
            loc = run.conf.target_coordinate(name, float(anchor[0]["fixed_value"]))
            records.append(dict(coordinate=loc, vector=str(vector.relative_to(ROOT))))
    return records


def continuation_seeds(name, number, slot):
    rows = seeds(name, number + 28, slot)
    if number >= 3:
        # The original V6 encoding reserved ten slots per batch. A full
        # endpoint round can contain up to seventeen slots. Keep the RNG
        # entropy unchanged and allocate a wider public identifier namespace.
        for row in rows:
            row["seed"] = row["root_seed"] * 1_000_000 + slot * 1000 + row["replicate"]
    return rows


def anchor_inputs(round_dir, slot, number, row, coordinate, run, occupied, neighbors):
    name = row["parameter"]
    label = f"{name}_{row['side'].lower()}_{slot:02d}"
    location = registered_value(run.conf, run.baseline_x(), name, coordinate)
    seed_rows = continuation_seeds(name, number, slot)
    for seed in seed_rows:
        for key in ("seed", "state_sha256"):
            if str(seed[key]) in occupied[key]:
                raise ValueError("Duplicate frozen seed or RNG state")
            occupied[key].add(str(seed[key]))
    spec = dict(batch=number + 28, slot=slot, parameter=name, side=row["side"], value=location,
                coordinate=coordinate, source="Three-readout V6 refinement")
    return round_dir / "anchors" / label, spec, seed_rows, neighbors


def new_anchor(inputs):
    folder, spec, seed_rows, neighbors = inputs
    folder.mkdir(parents=True)
    write(folder / "design.tsv", [spec])
    prepare(folder, spec, seed_rows, neighbors)
    ready = (folder / "anchors.tsv").is_file()
    label = folder.name
    tasks = [dict(anchor=label, replicate=r["replicate"], seed=r["seed"], mode="New frozen draw",
                  previous_sample="", observations_file_sha256="") for r in seed_rows] if ready else []
    return dict(anchor=label, parameter=spec["parameter"], side=spec["side"], value=spec["value"],
                coordinate=spec["coordinate"], inherited_from="", input_sha256=digest(folder / "FREEZE.sha256"),
                denominator=batch.B, planned=len(tasks), reused_verified=0,
                status="Ready" if ready else "Observed fit unresolved"), tasks


def choose_probe(row, points, run):
    """Consider one untested candidate per side on the registered fitting scale."""
    if row["status"] != "Unresolved":
        return None
    name = row["parameter"]
    coord = lambda v: run.conf.target_coordinate(name, float(v))
    inside = coord(row["supported"])
    outer = coord(row["excluded"] or row["domain_bound"])
    sign = 1 if row["side"] == "Upper" else -1
    assert sign * (outer - inside) > 0
    seen = {round(float(p["coordinate"]), 12) for p in points if p["parameter"] == name}
    if not row["excluded"] and round(outer, 12) not in seen:
        return outer
    if row["candidate"]:
        proposal = coord(row["candidate"])
        if round(proposal, 12) not in seen:
            return proposal
    # The finite half-resolution grid permits a further probe after the original
    # flank stop, including on sides whose current bracket is just above 0.02.
    mid = (inside + outer) / 2
    step = RESOLUTION / 2
    options = [i * step for i in range(1, round(1 / step))
               if sign * (i * step - inside) > 1e-9
               and sign * (outer - i * step) > 1e-9 and round(i * step, 12) not in seen]
    if not options:
        return None
    return min(options, key=lambda x: (
        min(abs(x - inside), abs(x - outer)) > RESOLUTION and bool(row["excluded"]),
        -min(abs(x - other) for other in seen | {inside, outer}), abs(x - mid)))


def batch_probes(row, points, run, closeout=False):
    first = choose_probe(row, points, run)
    if first is None:
        return []
    name = row["parameter"]
    from_coord = lambda v: run.conf.target_coordinate(name, float(v))
    span = abs(from_coord(row["excluded"] or row["domain_bound"]) - from_coord(row["supported"]))
    # Pick additional positions the serial policy would inspect if the first
    # test remained inconclusive. These marks only prevent duplicate planning.
    limit = 1
    if row["excluded"] and span > 2 * RESOLUTION:
        limit = 12 if closeout else 3
    elif not row["excluded"] and span >= .20:
        limit = 12 if closeout else 4
    chosen = [first]
    staged = list(points)
    for _ in range(1, limit):
        staged.append(dict(parameter=name, coordinate=chosen[-1]))
        next_probe = choose_probe(dict(row, candidate=""), staged, run)
        if next_probe is None:
            break
        chosen.append(next_probe)
    return chosen


def existing_seed_ids():
    catalogs = [*ORIGINAL.glob("batch_*/all_seeds.tsv"), *SECOND.glob("anchor_*/seed_manifest.tsv"),
                *OUT.glob("rounds/*/anchors/*/seed_manifest.tsv"),
                ARCHIVES / "20261124_joint_support_first_release_01" / "seed_manifest.tsv",
                ARCHIVES / "20261123_bootstrap_J_4anchors_B199_01" / "seed_manifest.tsv",
                SOURCE / "bootstrap_pilot_pairs.tsv"]
    occupied = collections.defaultdict(set)
    for filename in catalogs:
        for row in read(filename):
            for key in ("seed", "state_sha256"):
                if row.get(key):
                    occupied[key].add(row[key])
    return occupied


def collect(round_dir, number):
    specs = read(round_dir / "anchors.tsv")
    manifest = read(round_dir / "task_manifest.tsv")
    by_anchor = collections.defaultdict(list)
    for task in manifest:
        by_anchor[task["anchor"]].append(task)
    updates, dispositions, stats = [], [], []
    for spec in specs:
        anchor = round_dir / "anchors" / spec["anchor"]
        batch.check_seal(anchor / "FREEZE.sha256")
        assert digest(anchor / "FREEZE.sha256") == spec["input_sha256"]
        parameter = spec["parameter"]
        records = {int(r["replicate"]): r for r in read(anchor / "prior_pairs.tsv")}
        calls = {int(r["replicate"]): r for r in read(anchor / "admission.tsv")}
        initial = {int(r["replicate"]): r for r in read(anchor / "seed_manifest.tsv")}
        assert len(initial) == batch.B
        prior = records.copy()
        for task in by_anchor[spec["anchor"]]:
            index = int(task["replicate"])
            place = pair_dir(anchor, parameter, index)
            state = calls.get(index, {}).get("state", "not_admitted")
            completed = read(place / "execution.tsv")
            spent = ""
            if completed:
                event, = completed
                record, = read(place / "pair.tsv")
                batch.pair_receipt(anchor, record)
                assert event["seed"] == record["seed"] == task["seed"]
                assert event["status"] == record["status"] and state in (record["status"], "admitted")
                if task["previous_sample"]:
                    assert digest(place / "observations.tsv") == task["observations_file_sha256"]
                records[index] = record
                spent = event["new_cpu_seconds"]
            elif state in ("admitted", "technical_failure"):
                records.setdefault(index, dict(status="unresolved"))
            elif state not in ("not_admitted", "stopped_before_fit"):
                raise ValueError(f"Missing terminal receipt for frozen index {index}")
            dispositions.append(dict(round=number, task_id=task["task_id"], anchor=spec["anchor"],
                parameter=parameter, value=spec["value"], replicate=index, seed=task["seed"], admission=state,
                preflight_status=prior.get(index, {}).get("status", "unrun"),
                result=records.get(index, {}).get("status", "unrun"), new_cpu_seconds=spent))
        if spec["status"] == "Ready":
            observed, = read(anchor / "anchors.tsv")
            result = assess(parameter, spec["value"], float(observed["observed_statistic"]), list(records.values()))
            check_bounds({k: str(v) for k, v in result.items()},
                         [float(r["statistic"]) for r in records.values() if r["status"] == "verified"])
            write(anchor / "calibration.tsv", [result])
            stats.append(dict(anchor=spec["anchor"], **result))
            reason = f'{result["verified"]} verified, {result["unresolved"]} unresolved and {result["unrun"]} unrun frozen pairs'
            decision = result["decision"]
        else:
            decision, reason = "Inconclusive", "Observed restricted fit failed the start agreement gate"
        updates.append(dict(parameter=parameter, value=spec["value"], coordinate=spec["coordinate"],
              decision=decision, source="RED paired bootstrap", packet=str(anchor.relative_to(ARCHIVES)), reason=reason))
    write(round_dir / "pair_dispositions.tsv", dispositions)
    write(round_dir / "anchor_results.tsv", stats)
    sub = {r["phase"]: r["job_id"] for r in read(round_dir / "submission.tsv")}
    job_id = sub.get("pair_array", "")
    if job_id:
        accounting = scheduler("sacct", "-n", "-P", "-j", job_id,
             "--format=JobIDRaw,State,ExitCode,ElapsedRaw,TotalCPU,AllocCPUS")
        (round_dir / "slurm_accounting.tsv").write_text(
            "job_id\tstate\texit_code\telapsed_seconds\ttotal_cpu\tallocated_cpus\n" + accounting.replace("|", "\t") + "\n")
    write(round_dir / "accounting.tsv", [dict(round=number, array_job=job_id, submitted=len(manifest),
        new_verified=sum(r["result"] == "verified" and r["new_cpu_seconds"] != "" for r in dispositions),
        technical_or_interrupted=sum(r["admission"] in ("technical_failure", "admitted") and not r["new_cpu_seconds"] for r in dispositions),
        stopped_before_fit=sum(r["admission"] == "stopped_before_fit" for r in dispositions),
        unlaunched=sum(r["admission"] == "not_admitted" for r in dispositions),
        new_pair_core_hours=sum(float(r["new_cpu_seconds"] or 0) for r in dispositions) / 3600)])
    return updates


def submit(number, phase, dependency="", tasks=0):
    name = f"v6-confirm-1204-r{number:03d}-{phase}"
    active = scheduler("squeue", "--name", name, "-h", "-o", "%F").split()
    if active:
        raise RuntimeError(f"Job {name} already exists: {sorted(set(active))}; reconcile its submission receipt")
    ops = os.environ["V6_ROOT"]
    runtime = Path(ops) / "ops" / "runtime.sh"
    command = [sys.executable, "-Bu", str(Path(__file__).resolve()), phase, str(number)]
    shell = f"set -e; export V6_ROOT={shlex.quote(ops)}; source {shlex.quote(str(runtime))}; exec {shlex.join(command)}"
    args = ["--parsable", "--account=tao.li2", "--partition=red", "--qos=xxlarge", "--ntasks=1",
            "--cpus-per-task=1" if tasks else "--cpus-per-task=8",
            "--mem=2G" if tasks else "--mem=12G", "--time=12:00:00", "--chdir", str(ROOT),
            "--open-mode=append", "--job-name", name, "--output", str(OUT/"logs"/(name + "-%A_%a.out" if tasks else name + "-%j.out"))]
    if tasks:
        args.append(f"--array=1-{tasks}")
    if dependency:
        args.append(f"--dependency={dependency}")
    args.append(f"--wrap={shell}")
    job_id = scheduler("sbatch", *args).split(";")[0]
    if not re.fullmatch(r"\d+", job_id):
        raise ValueError("Missing Slurm job ID")
    return job_id


def check_inputs():
    batch.check_seal(ORIGINAL / "FINAL.sha256")
    code = Path(__file__).resolve().parent
    for r in read(OUT / "code_receipt.tsv"):
        assert digest(code / r["module"]) == r["sha256"]


def initial_check():
    assert not (OUT / "preflight.tsv").exists()
    batch.check_seal(ORIGINAL / "FINAL.sha256")
    batch.check_seal(SOURCE / "SHA256SUMS")
    run = Run(SOURCE)
    base = run.baseline_x()
    from scan import independent_score
    j = independent_score(run.model, run.conf.unmap(base)[0])["loss"]
    assert abs(j - float(read(SOURCE / "baseline.tsv")[0]["selected_loss"])) < 1e-7
    points = read(ORIGINAL / "tested_values.tsv")
    rows = inventory(run, points)
    assert all(r["status"] == previous_directions()[r["parameter"], r["side"]]["status"] for r in rows)
    proposals = eligible_prior(rows, points)
    assert sum(len(r[4]) for r in proposals) == 1914
    first = next(entry for entry in proposals if entry[4] and any(r["status"] == "verified" for r in entry[3].values()))
    verified = next(j for j, r in first[3].items() if r["status"] == "verified")
    controls = [audit_archived(first[2], first[0]["parameter"], verified)]
    unresolved = next((j for j, r in first[3].items() if r["status"] == "unresolved"), None)
    if unresolved is not None:
        controls.append(audit_archived(first[2], first[0]["parameter"], unresolved))
    for entry in proposals:
        if len(controls) > 1:
            break
        fails = [j for j, r in entry[3].items() if r["status"] == "unresolved"]
        if fails:
            controls.append(audit_archived(entry[2], entry[0]["parameter"], fails[0]))
    assert {c["replay_status"] for c in controls} == {"verified", "unresolved"}
    write(OUT / "preflight_pairs.tsv", controls)
    code = Path(__file__).resolve().parent
    write(OUT / "code_receipt.tsv", [dict(module=name, sha256=digest(code / name)) for name in SOURCE_MODULES])
    write(OUT / "preflight.tsv", [dict(status="Verified", recovered_anchor_candidates=len(proposals),
          previously_unrun_frozen_pairs=1914, pair_controls=len(controls), baseline_j=j,
          continuation_cpu_gate="None", first_wave_gate="None", cpus_each=1,
          python=sys.version.split()[0], native_sha256=digest(Path(os.environ["V6_NATIVE_LIB"])))])


def controller(number):
    check_inputs()
    assert read(OUT / "preflight.tsv")[0]["status"] == "Verified"
    run = Run(SOURCE)
    if number == 1:
        points = read(ORIGINAL / "tested_values.tsv")
    else:
        previous = OUT / "rounds" / f"round_{number - 1:03d}"
        before = read(previous / "input_points.tsv")
        newer = {point_key(r): r for r in collect(previous, number - 1)}
        points = [p for p in before if point_key(p) not in newer] + list(newer.values())
        totals = [r for p in sorted(OUT.glob("rounds/*/accounting.tsv")) for r in read(p)]
        write(OUT / "round_totals.tsv", totals)
    rows = inventory(run, points)
    summarize(rows, points, run, number)
    target = OUT / "rounds" / f"round_{number:03d}"
    target.mkdir(parents=True, exist_ok=False)
    write(target / "input_points.tsv", points)
    planned, manifest = [], []
    if number == 1:
        proposals = eligible_prior(rows, points)
        for index, proposal in enumerate(proposals, 1):
            entry, tasks = prior_anchor(target, index, proposal)
            planned.append(entry)
            manifest.extend(tasks)
        assert sum(r["mode"] == "Unrun frozen seed" for r in manifest) == 1914
    else:
        occupied = existing_seed_ids()
        inputs = []
        neighbor_cache = {}
        planned_sides = [entry for entry in rows if choose_probe(entry, points, run) is not None]
        for entry in planned_sides:
            probes = batch_probes(entry, points, run, closeout=len(planned_sides) <= 2)
            name = entry["parameter"]
            if name not in neighbor_cache:
                neighbor_cache[name] = near_vectors(name, run)
            for coordinate in probes:
                inputs.append(anchor_inputs(target, len(inputs) + 1, number, entry, coordinate, run,
                                           occupied, neighbor_cache[name]))
        workers = int(os.environ["SLURM_CPUS_PER_TASK"])
        if workers > 1 and len(inputs) > 1:
            with ProcessPoolExecutor(max_workers=min(workers, len(inputs))) as pool:
                results = list(pool.map(new_anchor, inputs))
        else:
            results = [new_anchor(entry) for entry in inputs]
        for spec, tasks in results:
            planned.append(spec)
            manifest.extend(tasks)
    if not planned:
        summarize(rows, points, run, number, final=True)
        return True
    write(target / "anchors.tsv", planned)
    manifest = [dict(task_id=i, **r) for i, r in enumerate(manifest, 1)]
    assert len({(r["anchor"], r["replicate"]) for r in manifest}) == len(manifest)
    assert len({r["seed"] for r in manifest}) == len(manifest)
    write(target / "task_manifest.tsv", manifest)
    members = [target / "anchors.tsv", target / "input_points.tsv"]
    if manifest:
        members.append(target / "task_manifest.tsv")
    batch.write_seal(target / "PLAN.sha256", members)
    current = os.environ["SLURM_JOB_ID"]
    dependency = f"afterok:{current}"
    if manifest:
        array = submit(number, "pair", dependency, len(manifest))
        write(target / "submission.tsv", [dict(phase="pair_array", job_id=array, tasks=len(manifest))])
        dependency += f",afterany:{array}"
    next_job = submit(number + 1, "controller", dependency)
    write(target / "submission.tsv", [dict(phase="next_controller", job_id=next_job, tasks=1)], append=True)
    print(f"Round {number}: {len(planned)} anchors, {len(manifest)} array tasks, next controller {next_job}.", flush=True)
    return False


def seal_completion():
    audited = [OUT / n for n in ("preflight.tsv", "preflight_pairs.tsv", "code_receipt.tsv", "progress.tsv",
               "endpoint_status.tsv", "tested_values.tsv", "requested_endpoints.tsv", "panel_a_data.tsv",
               "endpoint_figure.svg", "REPORT.html", "round_totals.tsv", "launch.tsv")]
    audited.extend(OUT.glob("controller_cpu_*.tsv"))
    audited.extend(OUT.glob("incident_*/*.tsv"))
    audited.extend(OUT.glob("incident_*/*.psv"))
    audited.extend(p for n in ("submission.tsv", "PLAN.sha256", "FREEZE.sha256", "accounting.tsv",
                               "pair_dispositions.tsv", "anchor_results.tsv", "slurm_accounting.tsv")
                   for p in OUT.glob("rounds/**/" + n))
    batch.write_seal(OUT / "FINAL.sha256", [p for p in audited if p.is_file()])
    batch.check_seal(OUT / "FINAL.sha256")
    print("V6 endpoint search reached its terminal disposition.", flush=True)


def pair(number):
    check_inputs()
    assert os.environ.get("SLURM_CPUS_PER_TASK") == "1"
    directory = OUT / "rounds" / f"round_{number:03d}"
    batch.check_seal(directory / "PLAN.sha256")
    idx = int(os.environ["SLURM_ARRAY_TASK_ID"])
    manifest = read(directory / "task_manifest.tsv")
    assert 1 <= idx <= len(manifest) and int(manifest[idx - 1]["task_id"]) == idx
    task = manifest[idx - 1]
    spec, = [r for r in read(directory / "anchors.tsv") if r["anchor"] == task["anchor"]]
    execute(directory, task, spec)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("preflight", "launch", "controller", "pair"))
    parser.add_argument("number", type=int, nargs="?", default=1)
    args = parser.parse_args()
    if args.phase == "pair":
        pair(args.number)
        return
    OUT.mkdir(exist_ok=True)
    (OUT / "logs").mkdir(exist_ok=True)
    with locked(OUT / ".controller.lock"):
        if args.phase == "preflight":
            initial_check()
        elif args.phase == "launch":
            check_inputs()
            assert (OUT / "preflight.tsv").is_file() and not (OUT / "launch.tsv").exists()
            launch = submit(1, "controller")
            write(OUT / "launch.tsv", [dict(job_id=launch)])
            print(f"V6 confirmation controller submitted as {launch}.")
        else:
            started = cpu()
            terminal = controller(args.number)
            children = resource.getrusage(resource.RUSAGE_CHILDREN)
            write(OUT / f"controller_cpu_{args.number:03d}.tsv",
                  [dict(job_id=os.environ["SLURM_JOB_ID"], cpu_seconds=cpu()-started,
                        child_cpu_seconds=children.ru_utime+children.ru_stime)])
            if terminal:
                seal_completion()


if __name__ == "__main__":
    main()

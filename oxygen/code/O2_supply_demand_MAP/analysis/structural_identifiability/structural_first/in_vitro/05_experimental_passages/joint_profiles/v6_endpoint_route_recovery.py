"""Continue unresolved endpoint pairs using only their sealed observations and starts."""

import argparse
import math
import os
from pathlib import Path

import numpy as np

import calibrate_bootstrap as batch
from bootstrap_pilot import bound_observations
from recover_bootstrap_pairs import Case, active_distance
from scan import ARCHIVES, MATERIAL_SEPARATION, apply_fixed, cpu, digest, exact_margins, read, write
from v6_pair_array import ArrayRefits, locked, pair_dir
from v6_precision_followup import STATIC_FILES
from v6_seven_recovery import (FROZEN_PAIR_FILES, LEDGERS, copy_inputs, pair_folder,
                               replay_endpoint, result_row, validate_result)
from v6_target_recovery import accounting


OUT = ARCHIVES / "20261205_v6_endpoint_routes_01"
RECOVERY = OUT / "recovery"
SEVEN = "20261205_v6_seven_confirmation_01"
REMAINING = "20261204_v6_remaining_confirmation_01"
PRECISION = "20261204_v6_precision_followup_01"
TARGETED = "20261204_v6_targeted_confirmation_01"
RAW = (
    (1, SEVEN, "a211_k_o_mis_upper", (21,), 17, (148, 179)),
    (2, TARGETED, "a12_n_O_lower", (1,), 20, (132, 142)),
    (3, PRECISION, "a11_k_o_mis_upper", (2, 3), 17, ()),
    (4, PRECISION, "a14_buffer_smax_upper", (2, 3), 20, (127,)),
)
CONTINUED = (
    ("a81_p_mis_base_lower", "p_mis_base", 1488, 2),
    ("a41_mu_hp_upper", "mu_hp", 731, 2),
)
STAGE_COUNTS = {1: 21, 2: 22, 3: 17, 4: 21}
SOURCE_FILES = (*FROZEN_PAIR_FILES, "start_failures.tsv", "recovery_pair.tsv",
                "recovery_execution.tsv", "RECEIPT.sha256")


def stage_dir(stage):
    assert stage in STAGE_COUNTS
    return RECOVERY / f"stage_{stage:02d}"


def sealed_table(archive, relative):
    entries = {name: sha for sha, name in batch.seal(archive / "FINAL.sha256")}
    path = archive / relative
    assert digest(path) == entries[str(relative)], path
    return read(path)


def archived_anchor(archive_name, label):
    archive = ARCHIVES / archive_name
    spec, = [row for row in sealed_table(archive, Path("precision_audit.tsv")) if row["anchor"] == label]
    anchor = archive / "anchors" / label
    assert digest(anchor / "FREEZE.sha256") == spec["input_sha256"]
    batch.check_seal(anchor / "FREEZE.sha256")
    original = ARCHIVES / spec["packet"]
    seal = original / "FREEZE.sha256"
    assert digest(seal) == spec["source_sha256"]
    entered = {name: sha for sha, name in batch.seal(seal)}
    for filename in STATIC_FILES:
        assert digest(anchor / filename) == entered[filename], filename
        if (original / filename).is_file():
            assert digest(original / filename) == entered[filename]
    slots = {int(row["replicate"]): row for row in read(anchor / "seed_manifest.tsv")}
    assert set(slots) == set(range(1, 1600))
    assert len(set(row["seed"] for row in slots.values())) == 1599
    return spec, anchor, original, slots


def task_row(spec, anchor, source_anchor, resume, slot, block, restricted, unrestricted):
    index, name = int(slot["replicate"]), spec["parameter"]
    assert slot["parameter"] == name
    return dict(source_archive=anchor.parents[1].name, source_anchor=anchor.name,
                raw_anchor=str(source_anchor.relative_to(ARCHIVES)),
                source=str(resume.relative_to(ARCHIVES)), parameter=name, value=spec["value"],
                coordinate=spec["coordinate"], replicate=index, seed=slot["seed"], block=block,
                restricted_requested=restricted, unrestricted_requested=unrestricted,
                anchor_seal_sha256=spec["input_sha256"])


def continued_rows():
    archive = ARCHIVES / SEVEN
    stage = archive / "recovery/stage_01"
    sealed = {name: sha for sha, name in batch.seal(archive / "FINAL.sha256")}
    collect_seal = stage / "COLLECT.sha256"
    assert digest(collect_seal) == sealed[str(collect_seal.relative_to(archive))]
    batch.check_seal(collect_seal)
    charge, = read(stage / "accounting.tsv")
    assert charge["quality_pass"] == "True"
    repairs = read(stage / "recovery_results.tsv")
    for label, name, index, count in CONTINUED:
        spec, anchor, _, slots = archived_anchor(REMAINING, label)
        row, = [r for r in repairs if r["source_anchor"] == label and int(r["replicate"]) == index]
        assert row["new_status"] == "unresolved" and row["reason"] == "restricted agreement"
        assert row["seed"] == slots[index]["seed"] and row["parameter"] == name
        resume = pair_dir(stage / label, name, index)
        assert (resume / "RECEIPT.sha256").is_file()
        yield task_row(spec, anchor, anchor, resume, slots[index], "Fresh", count, 0)


def original_owner(anchor, name, index):
    """Resolve an inherited raw pair using the same ownership rules as archive_records."""
    pair = pair_dir(anchor, name, index)
    if (pair / "execution.tsv").is_file():
        return anchor
    prior = read(anchor / "prior_pairs.tsv")
    if not prior:
        return anchor
    declaration, = [row for row in read(anchor.parents[1] / "anchors.tsv") if row["anchor"] == anchor.name]
    owner = ARCHIVES / declaration["inherited_from"]
    batch.check_seal(owner / "FREEZE.sha256")
    assert all(digest(owner / filename) == digest(anchor / filename)
               for filename in (*STATIC_FILES, "seed_manifest.tsv"))
    return owner


def source_rows(stage, targets=None):
    """Select only the registered failing frozen slots, with stable ordering."""
    assert stage in STAGE_COUNTS and targets is None
    if stage == 1:
        yield from continued_rows()
    _, archive_name, label, looks, fresh_count, inherited = next(row for row in RAW if row[0] == stage)
    spec, anchor, original, slots = archived_anchor(archive_name, label)
    archive = ARCHIVES / archive_name
    dispositions = {}
    for look in looks:
        relative = Path(f"stages/stage_{look:02d}/pair_dispositions.tsv")
        for row in sealed_table(archive, relative):
            if row["anchor"] != label:
                continue
            j = int(row["replicate"])
            assert j not in dispositions and row["seed"] == slots[j]["seed"]
            assert row["result"] in ("verified", "unresolved")
            dispositions[j] = row
    assert set(dispositions) == set(range(200, 1600))
    failures = [j for j, row in sorted(dispositions.items()) if row["result"] == "unresolved"]
    assert len(failures) == fresh_count == int(spec["fresh_unresolved"])
    frozen = {int(row["replicate"]): row for row in read(anchor / "prior_pairs.tsv")}
    assert set(j for j, row in frozen.items() if row["status"] == "unresolved") == set(inherited)
    assert len(inherited) + fresh_count == int(spec["pooled_unresolved"])
    for j in (*inherited, *failures):
        block = "Inherited" if j <= 199 else "Fresh"
        # On local syncs the original large raw pair tree may be absent. The worker
        # resolves ownership again against the full pinned RED source during preflight.
        raw = original if block == "Inherited" else anchor
        source = pair_dir(raw, spec["parameter"], j)
        yield task_row(spec, anchor, raw, source, slots[j], block, 1, 1)


def paths(task):
    anchor = ARCHIVES / task["source_archive"] / "anchors" / task["source_anchor"]
    raw = ARCHIVES / task["raw_anchor"]
    source = ARCHIVES / task["source"]
    if task["block"] == "Inherited":
        j, name = int(task["replicate"]), task["parameter"]
        raw = original_owner(raw, name, j)
        source = pair_dir(raw, name, j)
    return anchor, raw, source


def current_receipt(task, anchor, raw, source):
    assert digest(anchor / "FREEZE.sha256") == task["anchor_seal_sha256"]
    raw_pair = pair_dir(raw, task["parameter"], int(task["replicate"]))
    original, = read(raw_pair / "pair.tsv")
    batch.pair_receipt(raw, original)
    assert original["status"] == "unresolved"
    assert digest(raw_pair / "observations.tsv") == digest(source / "observations.tsv")
    assert digest(raw_pair / "pair.tsv") == digest(source / "pair.tsv")
    if source != raw_pair:
        batch.check_seal(source / "RECEIPT.sha256")
        current, = read(source / "recovery_pair.tsv")
        validate_result(current, read(source / "nesting_receipts.tsv"))
        assert current["status"] == "unresolved" and current["nested"] == "True"
        assert int(current["unrestricted_qualified_starts"]) >= 2
    else:
        current = original
    assert (current["seed"], current["parameter"], int(current["replicate"]), float(current["fixed_value"])) == (
        task["seed"], task["parameter"], int(task["replicate"]), float(task["value"]))
    assert original["observations_sha256"] == current["observations_sha256"]
    return current


def files_hash(folder):
    return {f"source_{name.lower().replace('.', '_')}_sha256": digest(folder / name)
            if (folder / name).is_file() else "" for name in SOURCE_FILES}


def first_reserve(source, arm):
    attempts = [row["attempt"] for filename in ("dispatches.tsv", "start_failures.tsv")
                for row in read(source / filename) if row.get("attempt") and row["arm"] == arm]
    reserves = [int(name.rsplit("_", 1)[1]) for name in attempts if "_reserve_" in name]
    return 1 + max([1, *reserves])


def manifest_rows(stage, targets=None):
    """Validate all source records and enumerate the actual unused recovery slots."""
    rows = []
    for task in source_rows(stage, targets):
        anchor, raw, source = paths(task)
        current = current_receipt(task, anchor, raw, source)
        if task["block"] == "Inherited":
            archived, = [row for row in read(anchor / "prior_pairs.tsv")
                         if int(row["replicate"]) == task["replicate"]]
            assert current == archived
        first = {f"{arm}_first": first_reserve(source, arm) for arm in batch.ARMS}
        if task["source_anchor"] == "a81_p_mis_base_lower":
            assert first["restricted_first"] == 5
        if task["source_anchor"] == "a41_mu_hp_upper":
            assert first["restricted_first"] == 3
        rows.append(dict(task_id=len(rows) + 1, **task, **first,
                         source_pair_sha256=digest(source / "pair.tsv"),
                         source_observations_sha256=digest(source / "observations.tsv"),
                         source_arrays_sha256=current["observations_sha256"], **files_hash(source)))
    assert len(rows) == len({row["seed"] for row in rows}) == STAGE_COUNTS[stage]
    return rows


def freeze(stage, targets=None):
    directory = stage_dir(stage)
    manifest, seal = directory / "task_manifest.tsv", directory / "PLAN.sha256"
    with locked(directory / ".freeze.lock"):
        rows = manifest_rows(stage, targets)
        if seal.is_file():
            batch.check_seal(seal)
            assert read(manifest) == [{k: str(v) for k, v in row.items()} for row in rows]
        else:
            write(manifest, rows)
            batch.write_seal(seal, [manifest])
        return read(manifest)


class MuRefits(ArrayRefits):
    """Favor exact-feasible projections of the existing qualified unrestricted basin."""

    def candidates(self, case, arm, kind, step):
        if self.current_start is not None or arm != "restricted":
            return super().candidates(case, arm, kind, step)
        assert kind == "reserve" and step in (2, 3)
        coefficient = self.conf.idx["class_log_odds"]
        projected_sources = sorted((row for row in self.rows[case.seed, "unrestricted"]
                                    if row["outcome"] == "qualified"), key=lambda row: float(row["loss"]))
        ordered = [("Projected qualified unrestricted endpoint", self.conf.vector(row))
                   for row in projected_sources]
        for row in self.rows[case.seed, arm]:
            if row["attempt"].endswith("_reserve_3") and row["outcome"] == "qualified":
                near = self.conf.vector(row).copy()
                near[coefficient] += .008 if near[coefficient] < .85 else -.008
                ordered.insert(0, ("Observation perturbation of qualified restricted reserve", near))
        for _, vector in list(ordered):
            near = vector.copy()
            near[coefficient] += .008 if near[coefficient] < .85 else -.008
            ordered.append(("Observation perturbation of projected endpoint", near))
        fixed = self.conf.constraints(*case.fit_target(arm))
        prior = [self.run.start(row) for row in read(self.out / "dispatches.tsv") if row["arm"] == arm]
        for label, vector in ordered:
            point = apply_fixed(vector, fixed)
            if (all(active_distance(self.conf, point, used, fixed) > MATERIAL_SEPARATION for used in prior)
                    and min(exact_margins(self.model, self.conf.unmap(point)[0])) >= 0):
                return label, point
        return super().candidates(case, arm, kind, step)


def fit_refits(anchor, task, archived):
    if task["source_anchor"] == "a81_p_mis_base_lower":
        from v6_endpoint_hard_repair import HardCaseRefits
        return HardCaseRefits(anchor, task, archived)
    if task["source_anchor"] == "a41_mu_hp_upper":
        return MuRefits(anchor, task["parameter"])
    return ArrayRefits(anchor, task["parameter"])


def confirm_start_separation(fit, case, before, new, authorized):
    identities = [(row["arm"], row["attempt"]) for row in new]
    assert len(set(identities)) == len(identities) and set(identities) <= authorized
    for i, row in enumerate(new):
        arm = row["arm"]
        fixed = fit.conf.constraints(*case.fit_target(arm))
        vector = fit.run.start(row)
        assert np.array_equal(vector, apply_fixed(vector, fixed))
        previous = [fit.run.start(r) for r in before + new[:i] if r["arm"] == arm]
        assert all(active_distance(fit.conf, vector, old, fixed) > MATERIAL_SEPARATION for old in previous)


def execute(task, anchor, source, dest, current):
    began = cpu()
    prefix = {name: read(source / name) for name in LEDGERS}
    copy_inputs(source, dest)
    # The original receipt remains in its immutable archive. Its copied relative
    # checksum list becomes historical once this continuation appends ledger rows.
    if (dest / "RECEIPT.sha256").is_file():
        (dest / "RECEIPT.sha256").replace(dest / "previous_source_seal.txt")
    for filename, rows in prefix.items():
        assert read(dest / filename)[:len(rows)] == rows
    assert digest(dest / "observations.tsv") == task["source_observations_sha256"]
    assert digest(dest / "observations_receipt.tsv") == task["source_observations_receipt_tsv_sha256"]
    assert digest(dest / "pair.tsv") == task["source_pair_sha256"]
    archived = prefix["refit_endpoints.tsv"]
    newer = read(dest / "refit_endpoints.tsv")[len(archived):]
    fit = fit_refits(anchor, task, archived)
    fit.out = dest
    fit.new = read(dest / "refit_budget_ledger.tsv")
    slot = next(row for row in read(anchor / "seed_manifest.tsv") if row["replicate"] == task["replicate"])
    assert slot["seed"] == task["seed"] and fit.value == float(task["value"])
    arrays, generated, checksum = batch.dataset(fit.model, fit.anchor, slot, dest)
    assert generated is None and checksum == current["observations_sha256"]
    case = Case(dict(slot, value=fit.value), arrays, dest)
    authorized = set()
    gate = True
    with bound_observations(fit.model, arrays):
        for entry in archived:
            replay_endpoint(fit, case, entry)
        replay = fit.audit_pair(case)
        assert replay["status"] == current["status"] and str(replay["nested"]) == current["nested"]
        assert all(replay[f"{arm}_qualified_starts"] == int(current[f"{arm}_qualified_starts"])
                   for arm in batch.ARMS)
        if task["source_anchor"] == "a81_p_mis_base_lower":
            gate = fit.preflight_gate(case)
        for entry in newer:
            replay_endpoint(fit, case, entry)
        replay = fit.audit_pair(case)
        for arm in batch.ARMS:
            first = int(task[f"{arm}_first"])
            for number in range(first, first + int(task[f"{arm}_requested"])):
                attempt = f"{case.seed}_{arm[0]}_reserve_{number}"
                authorized.add((arm, attempt))
                if not gate:
                    continue
                if replay[f"{arm}_qualified_starts"] >= 2 and (arm == "restricted" or replay["nested"]):
                    continue
                if all(row.get("attempt") != attempt for row in read(dest / "start_failures.tsv")):
                    fit.dispatch(case, arm, "reserve", number - 1)
                    replay = fit.audit_pair(case)
    before = prefix["dispatches.tsv"]
    after = read(dest / "dispatches.tsv")
    assert after[:len(before)] == before
    added = after[len(before):]
    confirm_start_separation(fit, case, before, added, authorized)
    assert gate or not added
    assert digest(dest / "observations.tsv") == task["source_observations_sha256"]
    validate_result(replay, read(dest / "nesting_receipts.tsv"))
    result = dict(current, **replay)
    summary = result_row(task, checksum, replay["status"], replay["statistic"],
                         replay["reason"] if gate else "Hard-case replay gate did not pass",
                         len(added), cpu() - began)
    write(dest / "route_pair.tsv", [result])
    write(dest / "route_execution.tsv", [summary])
    write(dest / "route_source_receipt.tsv", [dict(
        source=str(source.relative_to(ARCHIVES)), source_pair_sha256=task["source_pair_sha256"],
        source_observations_sha256=task["source_observations_sha256"],
        source_arrays_sha256=task["source_arrays_sha256"],
        source_prior_recovery_seal_sha256=task["source_receipt_sha256_sha256"])])
    files = [p for p in dest.iterdir() if p.is_file() and p.suffix in (".tsv", ".txt")]
    batch.write_seal(dest / "ROUTE.sha256", files)


def run_pair(stage):
    base = stage_dir(stage)
    batch.check_seal(base / "PLAN.sha256")
    tasks = read(base / "task_manifest.tsv")
    number = int(os.environ["SLURM_ARRAY_TASK_ID"])
    assert 1 <= number <= len(tasks)
    assert all(os.environ.get(key) == "1" for key in ("SLURM_CPUS_PER_TASK", "OPENBLAS_NUM_THREADS",
                                                     "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"))
    task = tasks[number - 1]
    assert int(task["task_id"]) == number
    anchor, raw, source = paths(task)
    assert all(task[key] == sha for key, sha in files_hash(source).items())
    current = current_receipt(task, anchor, raw, source)
    assert current["observations_sha256"] == task["source_arrays_sha256"]
    dest = pair_folder(base, task)
    with locked(base / "locks" / f"{number}.lock"):
        if (dest / "ROUTE.sha256").is_file():
            batch.check_seal(dest / "ROUTE.sha256")
        else:
            execute(task, anchor, source, dest, current)


def collect(stage):
    base = stage_dir(stage)
    with locked(base / ".collect.lock"):
        result_path, seal = base / "recovery_results.tsv", base / "COLLECT.sha256"
        if seal.is_file():
            batch.check_seal(seal)
            return read(result_path)
        batch.check_seal(base / "PLAN.sha256")
        tasks = read(base / "task_manifest.tsv")
        job, = read(base / "submission.tsv")
        assert len(tasks) == int(job["tasks"]) == STAGE_COUNTS[stage]
        charge = accounting(base, job["array"], len(tasks))
        rows = []
        missing = 0
        for task in tasks:
            dest = pair_folder(base, task)
            if not (dest / "ROUTE.sha256").is_file():
                missing += 1
                rows.append(result_row(task, task["source_arrays_sha256"], "unresolved", "",
                                       "No sealed route recovery receipt"))
                continue
            batch.check_seal(dest / "ROUTE.sha256")
            summary, = read(dest / "route_execution.tsv")
            result, = read(dest / "route_pair.tsv")
            for key in ("task_id", "source_archive", "source_anchor", "parameter", "value",
                        "replicate", "seed", "block", "restricted_requested", "unrestricted_requested"):
                assert summary[key] == task[key]
            assert result["seed"] == summary["seed"] and result["statistic"] == summary["statistic"]
            assert result["status"] == summary["new_status"]
            assert result["observations_sha256"] == summary["observations_sha256"] == task["source_arrays_sha256"]
            assert digest(dest / "observations.tsv") == summary["file_sha256"] == task["source_observations_sha256"]
            validate_result(result, read(dest / "nesting_receipts.tsv"))
            assert int(summary["added_starts"]) <= sum(int(task[f"{arm}_requested"]) for arm in batch.ARMS)
            if summary["new_status"] == "verified":
                assert math.isfinite(float(summary["statistic"])) and float(summary["statistic"]) >= 0
            rows.append(summary)
        charge.update(verified=sum(row["new_status"] == "verified" for row in rows),
                      unresolved=sum(row["new_status"] == "unresolved" for row in rows),
                      missing_receipts=missing, new_optimizer_starts=sum(int(row["added_starts"]) for row in rows),
                      quality_pass=missing == charge["red_task_nonzero_exits"] == 0)
        write(result_path, rows)
        write(base / "accounting.tsv", [charge])
        batch.write_seal(seal, [result_path, base / "accounting.tsv", base / "PLAN.sha256",
                                base / "submission.tsv", base / "slurm_accounting.tsv"])
        return read(result_path)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode", choices=("manifest", "preflight", "pair", "collect"))
    cli.add_argument("stage", type=int, choices=STAGE_COUNTS)
    args = cli.parse_args()
    if args.mode == "manifest":
        print(f"Verified {len(list(source_rows(args.stage)))} registered archived pairs.")
    elif args.mode == "preflight":
        print(f"Froze {len(freeze(args.stage))} immutable recovery tasks.")
    elif args.mode == "pair":
        run_pair(args.stage)
    else:
        print(f"Collected {len(collect(args.stage))} frozen pair dispositions.")

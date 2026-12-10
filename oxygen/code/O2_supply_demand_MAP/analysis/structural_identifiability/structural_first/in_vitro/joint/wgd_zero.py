"""Nested exact-zero WGD test under the frozen four-readout V7 design."""

import argparse
from hashlib import sha256
from pathlib import Path
import platform

import numpy as np
import scipy
from scipy.stats import beta

from fit import fit, saved
from prediction_sensitivity import TOLERANCES, changes, observations, sample_manifest
from records import digest, read, write
from support_bootstrap import (
    NEST, archive_draw, attempt, bound, choose_start, curvature_scales, draw,
    exact_score, generator, load_vector, open_culture, pair, qualified, seed_manifest,
)


LOOKS = (199, 1599, 6399)
MC_TAIL = 0.05 / (2 * len(LOOKS))
COMPONENTS = ("count", "death", "kary", "flow")
NAMESPACE = "20261206-v7-wgd-exact-zero-01"
WGD_SCALE = 1e-12
FLOW_HASH = "c6b1e560212287d20cea880b76ffdc48b3c3f3abd2f4f27b35b90fe05db82233"
WITNESSES = (
    ("b003_4_p_wgd", 2118.668173764789, "287ecb66ca337d7cf16dc2188814a517807bf17ea50a7fd5e05284ac7943138e"),
    ("b004_2_p_wgd", 2116.1335347496306, "aed81406da4303debe846314843092a4c208631c46d89336a01eac3723f6d106"),
)


def expanded(model):
    p = model.par
    j = p.indices["p_wgd"]
    assert p.log[j] and p.lo[j] == 1e-5 and p.hi[j] == 0.001
    # The floored flow loss can change steeply at very small positive doubling rates.
    p.log[j], p.zero[j], p.lo[j], p.scale[j] = False, True, 0.0, WGD_SCALE
    p.bottom = p.encode(p.lo)
    p.span = p.encode(p.hi) - p.bottom
    p.anchor = p.normal(p.reference[p.slots])
    return j


def preflight(source, archive, out):
    model = open_culture(source)
    assert sha256(model.mass.tobytes()).hexdigest() == FLOW_HASH
    paths = [(source / "F16_w1/baseline/best.tsv", 2114.4341768534573)]
    for name, value, checksum in WITNESSES:
        path = archive / f"anchors/{name}/generator.tsv"
        assert digest(path) == checksum
        paths.append((path, value))
    natural, old = [], []
    for path, expected in paths:
        x = load_vector(model, path)
        score, error, details = exact_score(model, x)
        margin = model.supply(x)[0]
        assert margin.min() >= 0 and error < 1e-6
        assert abs(score - expected) < 1e-6
        natural.append(model.par.unpack(x)[0][model.par.slots])
        old.append((score, observations(model, details), details["parts"], margin))
    j = expanded(model)
    rows, vectors = [], []
    for (path, _), p, (score, predictions, parts, margins) in zip(paths, natural, old):
        x = model.par.normal(p)
        vectors.append(x)
        refreshed, error, details = exact_score(model, x)
        new_predictions = observations(model, details)
        delta = changes(predictions, new_predictions)
        pred_error = max(np.max(abs(a)) for a in delta.values())
        component_error = max(abs(parts[k] - details["parts"][k]) for k in COMPONENTS)
        supply_error = max(abs(model.supply(x)[0] - margins))
        assert abs(refreshed - score) < 1e-6 and component_error < 1e-6
        assert pred_error < 1e-10 and supply_error < 1e-10
        rows.append(dict(witness=path.parent.name, source_sha256=digest(path), p_wgd=p[j],
                         old_score=score, new_score=refreshed, independent_error=error,
                         component_error=component_error, prediction_error=pred_error,
                         supply_error=supply_error, status="passed"))
    zero = vectors[0].copy()
    zero[j] = 0.0
    p, jac = model.par.unpack(zero)
    assert p[4] == 0.0 and not np.signbit(p[4]) and jac[j] > 0
    assert len(model.supply(zero)[0]) == 110
    zscore, _, details = exact_score(model, zero)
    observations(model, details)
    _, grad = model.evaluate(zero, 16, gradient=True)
    step = zero.copy()
    step[j] = 1e-5
    finite = (model.evaluate(step, 16)[0] - zscore) / step[j]
    relative = abs(finite - grad[j]) / max(1.0, abs(grad[j]))
    assert relative < 0.02, (finite, grad[j], relative)
    write(out / "preflight.tsv", rows)
    write(out / "zero_interface.tsv", [dict(native_wgd=p[4].hex(), analytic=grad[j],
                                           one_sided=finite, relative_error=relative,
                                           native_step=model.par.unpack(step)[0][4],
                                           mapping_scale=WGD_SCALE, supply_constraints=110, status="passed")])
    return model, j, vectors


def perturbations(primary, rng, fixed):
    starts = []
    for scale in (0.008, 0.025, 0.06):
        for _ in range(16):
            seed = np.clip(primary + rng.normal(0.0, scale, len(primary)), 0, 1)
            for j, value in fixed.items():
                seed[j] = value
            starts.append(seed)
    return starts


def observed_arm(model, out, arm, seeds, fixed, scales):
    path = out / f"observed_{arm}_attempts.tsv"
    bank = read(path) if path.exists() else []
    rng = np.random.default_rng(20261206 + len(fixed))
    candidates = [[x] for x in seeds[:4]]
    random = perturbations(seeds[0], rng, fixed)
    candidates.extend(np.array_split(random, 6 - len(candidates)))
    for i, group in enumerate(candidates, 1):
        attempt(model, path, f"Primary {i}", fixed, list(group) + random + seeds, bank, scales)
    for i in range(1, 3):
        best, passed = qualified(model, bank)
        if passed:
            break
        center = saved(model, best) if best else seeds[0]
        attempt(model, path, f"Reserve {i}", fixed,
                perturbations(center, rng, fixed) + random + seeds, bank, scales)
    best, passed = qualified(model, bank)
    if not passed:
        raise RuntimeError(f"The observed {arm} fit did not meet the qualification gate")
    write(out / f"observed_{arm}.tsv", [best])
    return saved(model, best)


def compare(model, out, null, full):
    js = []
    predictions = []
    components = []
    for x in (null, full):
        score, _, details = exact_score(model, x)
        js.append(score)
        predictions.append(observations(model, details))
        components.append(details["parts"])
    assert js[0] >= js[1] - NEST
    rows = [dict(component=k, zero=components[0][k], full=components[1][k],
                 zero_minus_full=components[0][k] - components[1][k]) for k in COMPONENTS]
    rows.append(dict(component="joint", zero=js[0], full=js[1], zero_minus_full=js[0] - js[1]))
    rows.append(dict(component="profiled_count_scale", zero=components[0]["sigma"],
                     full=components[1]["sigma"], zero_minus_full=components[0]["sigma"] - components[1]["sigma"]))
    write(out / "scores.tsv", rows)
    a, b = (model.par.unpack(x)[0][model.par.slots] for x in (null, full))
    write(out / "parameters.tsv", [dict(parameter=name, zero=u, full=v, zero_minus_full=u-v,
          lower=lo, upper=hi, zero_at_boundary=x <= 5e-7 or x >= 1-5e-7,
          full_at_boundary=y <= 5e-7 or y >= 1-5e-7)
          for name, u, v, lo, hi, x, y in zip(model.par.names, a, b, model.par.lo, model.par.hi, null, full)])
    labels, index = sample_manifest(model)
    write(out / "sample_index.tsv", index)
    linked = [r["series"] == "linked" for r in model.flows]
    measured = {"count": np.exp(model.y), "death": model.dead / model.eligible,
                "karyotype": model.kary / model.kary.sum(axis=1, keepdims=True), "flow": model.mass[linked]}
    delta = changes(predictions[1], predictions[0])
    errors = [changes(measured, p) for p in predictions]
    samples, distributions, summary = [], [], []
    for k, sample_ids in labels.items():
        vals = abs(delta[k])
        worst = int(np.argmax(vals))
        summary.append(dict(readout=k, samples=len(vals), tolerance=TOLERANCES[k],
                            median_change=float(np.median(vals)), maximum_change=vals[worst],
                            maximum_sample=sample_ids[worst], above_tolerance=sum(vals > TOLERANCES[k])))
        for i, name in enumerate(sample_ids):
            is_dist = measured[k].ndim == 2
            samples.append(dict(readout=k, sample=name, observed="" if is_dist else measured[k][i],
                                zero="" if is_dist else predictions[0][k][i],
                                full="" if is_dist else predictions[1][k][i], change=delta[k][i],
                                zero_error=errors[0][k][i], full_error=errors[1][k][i],
                                exceeds_tolerance=bool(vals[i] > TOLERANCES[k])))
            if is_dist:
                grid = np.arange(22, 155) if k == "karyotype" else np.linspace(0.5, 8.5, 200)
                distributions.extend(dict(readout=k, sample=name, coordinate=axis, observed=o, zero=u, full=v)
                                     for axis, o, u, v in zip(grid, measured[k][i], predictions[0][k][i], predictions[1][k][i]))
    write(out / "readout_summary.tsv", summary)
    write(out / "sample_predictions.tsv", samples)
    write(out / "distribution_predictions.tsv", distributions)
    return max(0.0, js[0] - js[1])


def prepare(source, archive, out):
    model, j, seeds = preflight(source, archive, out)
    center = seeds[0].copy()
    center[j] = 0.0
    scales = curvature_scales(model, center)
    null = observed_arm(model, out, "zero", seeds, {j: 0.0}, scales)
    full = observed_arm(model, out, "full", [null] + seeds, {}, scales)
    assert model.par.unpack(null)[0][4] == 0.0
    rise = compare(model, out, null, full)
    full_row, = read(out / "observed_full.tsv")
    zero_row, = read(out / "observed_zero.tsv")
    assert float(full_row["loss"]) <= min(2114.4341768534573, float(zero_row["loss"])) + NEST
    write(out / "solver_scales.tsv", [dict(parameter=k, scale=v) for k,v in zip(model.par.names, scales)])
    write(out / "seeds.tsv", seed_manifest("p_wgd", 0.0, total=LOOKS[-1], namespace=NAMESPACE))
    inputs = sorted((source / "inputs").glob("*.tsv"))
    inputs += [source / "build/culture.dylib", source / "build/flow_mass.npy", source / "F16_w1/baseline/best.tsv"]
    write(out / "source_hashes.tsv", [dict(source=str(p.relative_to(source)), sha256=digest(p)) for p in inputs])
    write(out / "software.tsv", [dict(python=platform.python_version(), numpy=np.__version__,
                                      scipy=scipy.__version__, native_sha256=digest(source / "build/culture.dylib"),
                                      scheduler="RED", qos="xxlarge", threads=1,
                                      tasks_per_pair=1, qos_max_walltime="12:00:00")])
    write(out / "design.tsv", [dict(flow_hash=sha256(model.mass.tobytes()).hexdigest(),
                                    observed_rise=rise, seed_hash=digest(out / "seeds.tsv"),
                                    null_hash=digest(out / "observed_zero.tsv"),
                                    full_hash=digest(out / "observed_full.tsv"),
                                    scales_hash=digest(out / "solver_scales.tsv"),
                                    look_points="199|1599|6399", mc_tail=MC_TAIL, status="passed")])


def pair_settings(source, out, index):
    model = open_culture(source)
    j = expanded(model)
    design, = read(out / "design.tsv")
    assert design["status"] == "passed" and design["flow_hash"] == FLOW_HASH
    for name, path in (("seed", "seeds.tsv"), ("null", "observed_zero.tsv"),
                       ("full", "observed_full.tsv"), ("scales", "solver_scales.tsv")):
        assert digest(out / path) == design[f"{name}_hash"]
    seeds = read(out / "seeds.tsv")
    assert 1 <= index <= len(seeds) == LOOKS[-1]
    seed = seeds[index - 1]
    assert int(seed["replicate"]) == index
    x = load_vector(model, out / "observed_zero.tsv")
    full = load_vector(model, out / "observed_full.tsv")
    assert model.par.unpack(x)[0][4] == 0.0
    scale_rows = read(out / "solver_scales.tsv")
    assert [r["parameter"] for r in scale_rows] == model.par.names
    scale = np.array([float(r["scale"]) for r in scale_rows])
    gen = generator(model, x)
    # The native arrays are already bound. Replace only the labels used when archiving draws.
    model.events = [f"E{i:03d}" for i in range(1, len(model.events) + 1)]
    return model, (x, full, {j: 0.0}, gen, FLOW_HASH, scale), seed


def recovery(source, out, index):
    model, settings, seed = pair_settings(source, out, index)
    old = out / "pairs" / str(index)
    folder = out / "recovery" / str(index)
    result = folder / "pair.tsv"
    if result.exists():
        return
    baseline = old / "pair.tsv"
    if baseline.exists():
        original, = read(baseline)
        assert original["status"] == "unresolved"
    if not (old / "observations.tsv").exists():
        return

    x, full, fixed, gen, flow_hash, scale = settings
    arrays = draw(model, gen, seed["entropy"])
    dataset_hash = archive_draw(model, arrays, folder)
    assert digest(old / "observations.tsv") == dataset_hash
    rng = np.random.default_rng(4820261206 + index)
    repairs = 0
    rpath, upath = (old / f"{arm}.tsv" for arm in ("restricted", "unrestricted"))
    rb, ub = (read(p) if p.exists() else [] for p in (rpath, upath))
    with bound(model, arrays):
        _, stress = model.evaluate(x, 16)
        assert np.max(abs(arrays[3] - stress["conditional"])) < 2e-12
        r, rok = qualified(model, rb)
        u, uok = qualified(model, ub)
        for arm, bank, restrictions, initial in (("restricted", rb, fixed, x), ("unrestricted", ub, {}, full)):
            for trial in range(1, 4):
                best, ok = qualified(model, bank)
                floor = min((float(q["loss"]) for q in bank if float(q["margin"]) >= 0), default=np.inf)
                r_floor = min((float(q["loss"]) for q in rb if float(q["margin"]) >= 0), default=np.inf)
                if ok and (arm == "restricted" or floor <= r_floor + NEST):
                    break
                center = saved(model, best) if best else initial
                starts = [center, saved(model, r) if r else x, initial]
                if u:
                    starts.append(saved(model, u))
                starts.extend(perturbations(center, rng, restrictions))
                start = choose_start(model, starts, restrictions, bank)
                if start is None:
                    break
                new = fit(model, start, 16, 1, restrictions, f"Recovery {trial}",
                          coordinate_scales=scale, max_iterations=420)
                bank.append(new)
                repairs += 1
                write(folder / f"{arm}.tsv", bank)
            r, rok = qualified(model, rb)
            u, uok = qualified(model, ub)
        delta, floor_delta, error, nested = "", "", "", False
        if r and u:
            rvec = saved(model, r)
            assert model.par.unpack(rvec)[0][4] == 0.0
            rr, er, _ = exact_score(model, rvec)
            uu, eu, _ = exact_score(model, saved(model, u))
            error = max(er, eu, abs(rr - float(r["loss"])), abs(uu - float(u["loss"])))
            delta = rr - uu
            floor_delta = (min(float(q["loss"]) for q in rb if float(q["margin"]) >= 0)
                           - min(float(q["loss"]) for q in ub if float(q["margin"]) >= 0))
            nested = min(delta, floor_delta) >= -NEST and error < 1e-6
    assert sha256(model.mass.tobytes()).hexdigest() == flow_hash
    ok = rok and uok and nested
    write(result, [dict(replicate=index, status="verified" if ok else "unresolved",
                        statistic=max(0, delta) if ok else "", signed=delta,
                        restricted_reproduced=rok, unrestricted_reproduced=uok,
                        nested=nested, floor_delta=floor_delta, replay_error=error,
                        dataset_hash=dataset_hash, flow_hash=flow_hash, optimizations=repairs)])


def interval(total, exceed, unknown):
    lo = (1 + exceed) / (total + 1)
    hi = (1 + exceed + unknown) / (total + 1)
    mc_low = float(beta.ppf(MC_TAIL, exceed, total - exceed + 1)) if exceed else 0.0
    top = exceed + unknown
    mc_high = float(beta.ppf(1 - MC_TAIL, top + 1, total - top)) if top < total else 1.0
    decision = "inconclusive"
    if max(hi, mc_high) < 0.05:
        decision = "exclude_zero"
    elif min(lo, mc_low) > 0.05:
        decision = "retain_zero"
    return dict(tail_lower=lo, tail_upper=hi, mc_lower=mc_low, mc_upper=mc_high, decision=decision)


def collect(out, total, label):
    assert total in LOOKS
    design, = read(out / "design.tsv")
    rise = float(design["observed_rise"])
    verified = unknown = unrun = exceed = 0
    candidates = []
    ledger = []
    for index in range(1, total + 1):
        old = out / "pairs" / str(index)
        paths = [old / "pair.tsv", out / "recovery" / str(index) / "pair.tsv"]
        row = dict(replicate=index, status="unrun_or_no_receipt", statistic="", exceedance="",
                   recovery_status="", source="", dataset_hash="", flow_hash="")
        for path in paths:
            if not path.exists():
                continue
            rec, = read(path)
            assert int(rec["replicate"]) == index and rec["flow_hash"] == FLOW_HASH
            obs = path.parent / "observations.tsv"
            assert digest(obs) == rec["dataset_hash"]
            if path == paths[1]:
                assert digest(old / "observations.tsv") == rec["dataset_hash"]
                row["recovery_status"] = rec["status"]
            row.update(status=rec["status"], statistic=rec["statistic"],
                       source=str(path.relative_to(out)), dataset_hash=rec["dataset_hash"], flow_hash=rec["flow_hash"])
        if row["status"] == "verified":
            verified += 1
            row["exceedance"] = float(row["statistic"]) >= rise
            exceed += row["exceedance"]
        elif row["status"] == "unresolved":
            unknown += 1
        else:
            unrun += 1
        if row["status"] != "verified" and (old / "observations.tsv").exists() and not paths[1].exists():
            candidates.append(index)
        ledger.append(row)
    all_unknown = unknown + unrun
    bands = interval(total, exceed, all_unknown)
    remaining = all_unknown - len(candidates)
    can_exclude = interval(total, exceed, remaining)["decision"] == "exclude_zero"
    can_retain = interval(total, exceed + len(candidates), remaining)["decision"] == "retain_zero"
    write(out / f"ledger_{total}_{label}.tsv", ledger)
    write(out / f"look_{total}_{label}.tsv", [dict(total=total, verified=verified,
          unresolved=unknown, no_receipt=unrun, exceedances=exceed, observed_rise=rise,
          recoverable=len(candidates), recovery_could_decide=(can_exclude or can_retain), **bands)])
    if candidates:
        write(out / f"recovery_candidates_{total}_{label}.tsv", [dict(replicate=i) for i in candidates])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("validate", "prepare", "pair", "recover", "collect"))
    parser.add_argument("source", type=Path)
    parser.add_argument("archive", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--index", type=int)
    parser.add_argument("--label", default="initial", choices=("initial", "after_recovery"))
    args = parser.parse_args()
    if args.action == "validate":
        preflight(args.source, args.archive, args.out)
    elif args.action == "prepare":
        prepare(args.source, args.archive, args.out)
    elif args.action == "pair":
        model, settings, seed = pair_settings(args.source, args.out, args.index)
        pair(model, settings, seed, args.out / "pairs" / str(args.index))
    elif args.action == "recover":
        recovery(args.source, args.out, args.index)
    else:
        collect(args.out, args.index, args.label)


if __name__ == "__main__":
    main()

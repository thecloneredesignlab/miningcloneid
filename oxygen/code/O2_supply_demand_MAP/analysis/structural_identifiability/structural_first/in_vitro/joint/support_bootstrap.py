"""Paired bootstrap with the measured 16 flow curves fixed in every refit."""

import argparse
from collections import deque
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from contextlib import contextmanager
from hashlib import sha256
from pathlib import Path
from time import process_time

import numpy as np
from scipy.special import expit, logit, xlogy
from scipy.stats import beta

from audit import independent
from fit import fit, saved
from model import Culture, EPS
from records import digest, read, write


WAVE = 25
TOTAL = 199
AGREEMENT = 0.02
NEST = 1e-6
CARRIERS = {"p_misseg": "k_o_mis", "buffer_beta": "buffer_n_exp"}
FIRST = [
    ("p_misseg", 0),
    ("buffer_beta", 0),
    ("p_misseg", 0.016633743554611124),
    ("buffer_beta", 0.9906665556049095),
]
SEED_NAMESPACE = "20261125-culture-support-16-flow-v1"
FIT_FIELDS = ("count", "death", "kary", "flow")


def open_culture(source):
    model = Culture(source / "inputs", source / "build/culture.dylib")
    frozen = source / "build/flow_mass.npy"
    if frozen.is_file():
        # Preserve the measured mass bits across different exp and reduction routines.
        receipt, = read(source / "build/flow_mass_receipt.tsv")
        for name in ("curves", "flow"):
            if digest(source / "inputs" / f"{name}.tsv") != receipt[f"{name}_sha256"]:
                raise ValueError(f"Frozen flow input mismatch: {name}")
        mass = np.load(frozen, allow_pickle=False)
        if (
            mass.shape != model.mass.shape
            or not np.isfinite(mass).all()
            or np.max(np.abs(mass - model.mass)) > 1e-14
            or sha256(mass.tobytes()).hexdigest() != receipt["mass_sha256"]
        ):
            raise ValueError("Frozen flow mass failed the portability check")
        model.mass = mass
    return model


def mapping(model, name, coord, x):
    fixed = {model.par.indices[name]: coord}
    if coord == 0 and name in CARRIERS:
        j = model.par.indices[CARRIERS[name]]
        fixed[j] = x[j]
    return fixed


def exact_score(model, x):
    total, parts = model.evaluate(x, 16)
    independently = independent(model, x, 16, 1, parts)
    error = max(abs(parts["parts"][k] - independently[k]) for k in FIT_FIELDS)
    if error > 1e-6 or abs(total - sum(independently.values())) > 1e-6:
        raise ArithmeticError("Four-readout score replay failed")
    return total, error, parts


def qualified(model, fits):
    feasible = [r for r in fits if float(r["margin"]) >= 0 and np.isfinite(float(r["loss"]))]
    if not feasible:
        return None, False
    low = min(feasible, key=lambda r: float(r["loss"]))
    close = [
        r
        for r in feasible
        if str(r["qualified"]) == "True" and float(r["loss"]) - float(low["loss"]) <= AGREEMENT
    ]
    starts = [np.array([float(r["start_" + k]) for k in model.par.names]) for r in close]
    agrees = any(np.max(abs(a - b)) > 1e-4 for i, a in enumerate(starts) for b in starts[:i])
    accepted = min(close, key=lambda r: float(r["loss"])) if agrees else low
    return accepted, agrees


def fit_sources(model, source, name, value, baseline):
    grid = read(source / "F16_w1" / name / "grid.tsv")
    hits = [(i, r) for i, r in enumerate(grid) if float(r["value"]) == value]
    if not hits:
        return None
    ((i, row),) = hits
    if row["status"] != "verified":
        return None
    bank = read(source / "F16_w1" / name / f"point_{i:02d}.tsv")
    fits = [r for r in bank if float(r["margin"]) >= 0]
    best = min(fits, key=lambda r: float(r["loss"]))
    return float(row["normalized"]), saved(model, best), float(row["loss"])


def generator(model, center):
    p, _ = model.par.unpack(center)
    _, _, details = exact_score(model, center)
    means = np.log(np.maximum(details["visible"], 1))
    # Preserve the within-passage covariance, including irregular recorded day gaps.
    steps = p[54] ** model.gap
    sigma = details["parts"]["sigma"]
    logodds = logit((details["reference"] - EPS) / (1 - 2 * EPS))
    concentration = 10 ** p[58]
    return means, steps, sigma, logodds, p[56], concentration, details["kary"]


def seed_manifest(name, coord, *, total=TOTAL, namespace=SEED_NAMESPACE):
    key = sha256(f"{namespace}|{name}|{coord:.17g}".encode()).hexdigest()
    words = [int(key[i : i + 8], 16) for i in range(0, 32, 8)]
    return [dict(replicate=i, entropy=" ".join(map(str, [*words, i]))) for i in range(1, total + 1)]


def draw(model, gen, entropy):
    means, steps, sigma, logodds, loading, concentration, probs = gen
    rng = np.random.default_rng(np.random.SeedSequence(list(map(int, entropy.split()))))
    innovations = rng.normal(0, sigma, size=len(means))
    residual = innovations.copy()
    for i, prev in enumerate(model.prev):
        if prev >= 0:
            correlation = steps[i]
            residual[i] = (
                correlation * residual[prev] + np.sqrt(1 - correlation**2) * innovations[i]
            )
    counts = means + residual
    death_probability = EPS + (1 - 2 * EPS) * expit(logodds + loading * residual[model.dr])
    nuisance = rng.beta(concentration * death_probability, concentration * (1 - death_probability))
    dead = rng.binomial(model.eligible.astype(int), nuisance).astype(float)
    kary = np.stack(
        [rng.multinomial(int(size), prob) for size, prob in zip(model.kary.sum(axis=1), probs)]
    ).astype(float)
    assert counts.shape == (225,) and np.isfinite(counts).all()
    assert dead.shape == (195,) and np.all((dead >= 0) & (dead <= model.eligible))
    assert kary.shape == (6, 133) and np.array_equal(kary.sum(axis=1), model.kary.sum(axis=1))
    return counts, dead, kary, death_probability


@contextmanager
def bound(model, arrays):
    old = model.y, model.dead, model.kary, model.dconst, model.kconst
    model.y, model.dead, model.kary = arrays[:3]
    k, m = model.dead, model.eligible
    h = model.kary
    model.dconst = (xlogy(k, k / m) + xlogy(m - k, 1 - k / m)).sum()
    model.kconst = xlogy(h, h / h.sum(axis=1, keepdims=True)).sum()
    try:
        yield
    finally:
        model.y, model.dead, model.kary, model.dconst, model.kconst = old


def archive_draw(model, arrays, folder):
    rows = [
        {"readout": "log_count", "event": event, "bin": "", "value": y}
        for event, y in zip(model.events, arrays[0])
    ]
    rows.extend(
        {"readout": "dead", "event": model.events[i], "bin": "", "value": y}
        for i, y in zip(model.dr, arrays[1])
    )
    rows.extend(
        {"readout": "karyotype", "event": model.events[i], "bin": k + 22, "value": y}
        for i, hist in zip(model.kr, arrays[2])
        for k, y in enumerate(hist)
    )
    file = folder / "observations.tsv"
    if file.exists():
        previous = read(file)
        assert len(previous) == len(rows)
        for old, new in zip(previous, rows):
            assert all(old[k] == str(new[k]) for k in new)
    else:
        write(file, rows)
    return digest(file)


def projected(x, fixed):
    out = np.clip(x.copy(), 0, 1)
    for j, value in fixed.items():
        out[j] = value
    return out


def choose_start(model, seeds, fixed, fits):
    candidates = [projected(x, fixed) for x in seeds if x is not None]
    tried = [np.array([float(r["start_" + k]) for k in model.par.names]) for r in fits]
    for x in candidates:
        proposals = [x]
        for name in ("rho", "class_log_odds", "shared_count_loading", "misseg_dead_share"):
            j = model.par.indices[name]
            for delta in (0.008, 0.026):
                y = x.copy()
                y[j] += delta if y[j] < 0.85 else -delta
                proposals.append(projected(y, fixed))
        for y in proposals:
            if all(np.max(abs(y - z)) > 1e-4 for z in tried) and min(model.supply(y)[0]) >= 0:
                return y
    return None


def curvature_scales(model, anchor):
    """Choose solver units from the measured-data curvature at a frozen endpoint."""
    diagonal = []
    for j, val in enumerate(anchor):
        lo, hi = anchor.copy(), anchor.copy()
        lo[j], hi[j] = max(0, val - 0.0002), min(1, val + 0.0002)
        _, g0 = model.evaluate(lo, 16, gradient=True)
        _, g1 = model.evaluate(hi, 16, gradient=True)
        diagonal.append(abs(g1[j] - g0[j]) / (hi[j] - lo[j]))
    scales = np.clip(np.sqrt(38 / np.maximum(diagonal, 19)), 0.005, 1.4)
    assert np.isfinite(scales).all()
    return scales


def attempt(model, folder, label, fixed, seeds, bank, scales=None):
    if any(r["start"] == label for r in bank):
        return
    x = choose_start(model, seeds, fixed, bank)
    if x is None:
        return
    result = fit(
        model,
        x,
        16,
        1,
        fixed,
        label,
        coordinate_scales=scales,
        max_iterations=220 if scales is not None else 155,
    )
    bank.append(result)
    write(folder, bank)


def pair(model, settings, seed, folder):
    begin = process_time()
    receipt = folder / "pair.tsv"
    if receipt.is_file():
        (rec,) = read(receipt)
        assert rec["dataset_hash"] == digest(folder / "observations.tsv")
        return rec
    x, baseline, fixed, gen, flow_hash, scales = settings
    arrays = draw(model, gen, seed["entropy"])
    dataset_hash = archive_draw(model, arrays, folder)
    rp = folder / "restricted.tsv"
    up = folder / "unrestricted.tsv"
    r = read(rp) if rp.exists() else []
    u = read(up) if up.exists() else []
    with bound(model, arrays):
        _, stress = model.evaluate(x, 16)
        assert np.max(abs(arrays[3] - stress["conditional"])) < 2e-12
        attempt(model, rp, "Null generator", fixed, [x, baseline], r, scales)
        attempt(model, rp, "Measured baseline projected", fixed, [baseline, x], r, scales)
        r0, rok = qualified(model, r)
        if r0 and not rok:
            attempt(
                model, rp, "Restricted reserve", fixed, [saved(model, r0), x, baseline], r, scales
            )
            r0, rok = qualified(model, r)
        restricted = saved(model, r0) if r0 else None
        attempt(model, up, "Embedded restricted floor", {}, [restricted, baseline, x], u, scales)
        attempt(model, up, "Measured baseline", {}, [baseline, restricted, x], u, scales)
        u0, uok = qualified(model, u)
        if not uok or (u0 and r0 and float(u0["loss"]) > float(r0["loss"]) + NEST):
            incumbent = saved(model, u0) if u0 else None
            nested_already = u0 and r0 and float(u0["loss"]) <= float(r0["loss"]) + NEST
            attempt(
                model,
                up,
                "Unrestricted reserve",
                {},
                [incumbent, restricted, x] if nested_already else [restricted, incumbent, x],
                u,
                scales,
            )
            u0, uok = qualified(model, u)
        delta, floor_delta, error, nested = "", "", "", False
        if r0 and u0:
            rr, er, _ = exact_score(model, restricted)
            uu, eu, _ = exact_score(model, saved(model, u0))
            error = max(er, eu, abs(rr - float(r0["loss"])), abs(uu - float(u0["loss"])))
            delta = rr - uu
            feasible_r = min(float(q["loss"]) for q in r if float(q["margin"]) >= 0)
            feasible_u = min(float(q["loss"]) for q in u if float(q["margin"]) >= 0)
            floor_delta = feasible_r - feasible_u
            nested = min(delta, floor_delta) >= -NEST and error < 1e-6
            assert all(restricted[j] == v for j, v in fixed.items())
    assert sha256(model.mass.tobytes()).hexdigest() == flow_hash
    cpu = max(process_time() - begin, sum(float(r["cpu"]) for r in r + u))
    result = dict(
        replicate=int(seed["replicate"]),
        status="verified" if rok and uok and nested else "unresolved",
        statistic=max(0, delta) if rok and uok and nested else "",
        signed=delta,
        restricted_reproduced=rok,
        unrestricted_reproduced=uok,
        nested=nested,
        floor_delta=floor_delta,
        replay_error=error,
        dataset_hash=dataset_hash,
        flow_hash=flow_hash,
        optimizations=len(r) + len(u),
        cpu_seconds=cpu,
    )
    write(receipt, [result])
    return result


def load_vector(model, file):
    (row,) = read(file)
    return saved(model, row)


def prepare_anchor(model, source, anchor, name, value, coord=None, *, total=TOTAL,
                   seed_namespace=SEED_NAMESPACE, continuation_starts=(), observed_bank=None):
    baseline_path = source / "F16_w1/baseline/best.tsv"
    base = load_vector(model, baseline_path)
    center, _, _ = exact_score(model, base)
    assert abs(center - float(read(baseline_path)[0]["loss"])) < 1e-6
    assert min(model.supply(base)[0]) >= 0
    from_grid = fit_sources(model, source, name, value, base)
    if observed_bank is not None:
        assert coord is not None
        bank = read(observed_bank)
        point, ok = qualified(model, bank)
        if not ok:
            return False
        x, archived = saved(model, point), float(point["loss"])
        write(anchor / "observed_replay_witness.tsv", bank)
    elif from_grid is not None:
        coord, x, archived = from_grid
    else:
        assert coord is not None
        fixed = mapping(model, name, coord, base)
        grid = read(source / "F16_w1" / name / "grid.tsv")
        alternatives = []
        for candidate in sorted(grid, key=lambda r: abs(float(r["normalized"]) - coord)):
            if candidate["status"] == "verified":
                old = fit_sources(model, source, name, float(candidate["value"]), base)
                alternatives.append(old[1])
        seeds = [*continuation_starts, *alternatives[:4], base]
        bank = []
        for label in (
            "Left or right continuation",
            "Independent continuation",
            "Reserve continuation",
        ):
            attempt(model, anchor / "null_attempts.tsv", label, fixed, seeds, bank)
            point, ok = qualified(model, bank)
            if ok:
                break
        if not ok:
            return False
        x, archived = saved(model, point), float(point["loss"])
    loss, replay, obs = exact_score(model, x)
    assert abs(archived - loss) < 1e-6 and loss >= center - NEST
    assert abs(float(x[model.par.indices[name]]) - coord) < 2e-12
    assert min(model.supply(x)[0]) >= 0
    if value == 0 and name in CARRIERS:
        assert model.par.unpack(x)[0][model.par.slots[model.par.indices[name]]] == 0
        alt = x.copy()
        j = model.par.indices[CARRIERS[name]]
        alt[j] = 0.35 if x[j] > 0.5 else 0.75
        d, _, _ = exact_score(model, alt)
        assert abs(d - loss) < 1e-8
    flow_hash = sha256(model.mass.tobytes()).hexdigest()
    preview = generator(model, x)
    seeds = seed_manifest(name, coord, total=total, namespace=seed_namespace)
    sample = draw(model, preview, seeds[0]["entropy"])
    assert all(
        np.array_equal(a, b) for a, b in zip(sample, draw(model, preview, seeds[0]["entropy"]))
    )
    with bound(model, sample):
        _, _, d = exact_score(model, x)
        assert max(abs(d["conditional"] - sample[3])) < 2e-12
        assert d["parts"]["flow"] == obs["parts"]["flow"]
    assert abs(exact_score(model, x)[0] - loss) < 1e-8
    write(anchor / "generator.tsv", [{f"x_{k}": v for k, v in zip(model.par.names, x)}])
    scales = curvature_scales(model, x)
    write(
        anchor / "solver_scaling.tsv",
        [dict(scale=scale, parameter=name) for name, scale in zip(model.par.names, scales)],
    )
    write(anchor / "seeds.tsv", seeds)
    write(
        anchor / "design.tsv",
        [
            dict(
                parameter=name,
                fixed_value=value,
                coordinate=coord,
                nflow=16,
                weight=1,
                observed_baseline=center,
                observed_restricted=loss,
                observed_rise=max(0, loss - center),
                flow_hash=flow_hash,
                score_error=replay,
                generator_hash=digest(anchor / "generator.tsv"),
                seed_hash=digest(anchor / "seeds.tsv"),
            )
        ],
    )
    return True


_WORKER = None


def initialize(source):
    global _WORKER
    _WORKER = open_culture(source)


def task(work):
    source, anchor, index = work
    (design,) = read(anchor / "design.tsv")
    assert digest(anchor / "generator.tsv") == design["generator_hash"]
    assert digest(anchor / "seeds.tsv") == design["seed_hash"]
    x = load_vector(_WORKER, anchor / "generator.tsv")
    base = load_vector(_WORKER, source / "F16_w1/baseline/best.tsv")
    fix = mapping(_WORKER, design["parameter"], float(design["coordinate"]), x)
    seed = read(anchor / "seeds.tsv")[index - 1]
    assert int(seed["replicate"]) == index
    scales = anchor / "solver_scaling.tsv"
    scaling = np.array([float(r["scale"]) for r in read(scales)]) if scales.exists() else None
    return pair(
        _WORKER,
        (x, base, fix, generator(_WORKER, x), design["flow_hash"], scaling),
        seed,
        anchor / "draws" / f"{index:03d}",
    )


def outcomes(anchor):
    return [read(p)[0] for p in sorted(anchor.glob("draws/*/pair.tsv"))]


def summarize_draws(anchor_name, spec, draws, *, total=TOTAL):
    valid = [p for p in draws if p["status"] == "verified"]
    k = sum(float(p["statistic"]) >= float(spec["observed_rise"]) for p in valid)
    f = total - len(valid)
    lo = (1 + k) / (total + 1)
    hi = (1 + k + f) / (total + 1)
    mc_low = float(beta.ppf(0.025, k, total - k + 1)) if k else 0.0
    mc_high = float(beta.ppf(0.975, k + f + 1, total - k - f)) if k + f < total else 1.0
    decision = "Inconclusive"
    if len(draws) == total or len(draws) - len(valid) >= 10:
        if hi < 0.05 and mc_high < 0.05:
            decision = "Excluded"
        elif lo > 0.05 and mc_low > 0.05:
            decision = "Retained"
    return dict(
        anchor=anchor_name,
        **spec,
        processed=len(draws),
        verified=len(valid),
        unresolved=len(draws) - len(valid),
        unrun=total - len(draws),
        exceedances=k,
        p_lower=lo,
        p_upper=hi,
        mc_lower=mc_low,
        mc_upper=mc_high,
        decision=decision,
        core_hours=sum(float(x["cpu_seconds"]) for x in draws) / 3600,
    )


def summary(anchor, *, total=TOTAL):
    (spec,) = read(anchor / "design.tsv")
    r = summarize_draws(anchor.name, spec, outcomes(anchor), total=total)
    write(anchor / "calibration.tsv", [r])
    return r


def execute(source, anchors, target, budget, *, total=TOTAL, workers=4):
    starting = sum(summary(a, total=total)["core_hours"] for a in anchors)
    prior = {a: outcomes(a) for a in anchors}
    completed = {(a, int(r["replicate"])) for a in anchors for r in prior[a]}
    misses = {a: sum(r["status"] != "verified" for r in prior[a]) for a in anchors}
    queue = deque((a, i) for i in range(1, target + 1) for a in anchors if (a, i) not in completed)
    with ProcessPoolExecutor(max_workers=workers, initializer=initialize, initargs=(source,)) as pool:
        running = {}
        while running or queue:
            while queue and len(running) < workers and starting < budget - 0.12:
                anchor, index = queue.popleft()
                if target == WAVE or misses[anchor] < 10:
                    running[pool.submit(task, (source, anchor, index))] = anchor, index
            if not running:
                break
            finished, _ = wait(running, return_when=FIRST_COMPLETED)
            for future in finished:
                anchor, index = running.pop(future)
                r = future.result()
                starting += float(r["cpu_seconds"]) / 3600
                misses[anchor] += r["status"] != "verified"
                print(
                    anchor.name,
                    index,
                    r["status"],
                    f'{float(r["cpu_seconds"]):.2f} CPU seconds',
                    flush=True,
                )
    for anchor in anchors:
        summary(anchor, total=total)


def wave_gate(anchors, output, budget=28, *, total=TOTAL):
    rows = []
    for anchor in anchors:
        wave = [p for p in outcomes(anchor) if int(p["replicate"]) <= WAVE]
        planned = 1.25 * np.quantile([float(r["cpu_seconds"]) for r in wave], 0.75) if wave else 0
        actual = sum(float(r["cpu_seconds"]) for r in wave)
        projected = (actual + planned * (total - len(wave))) / 3600
        verified = sum(p["status"] == "verified" for p in wave)
        rows.append(
            dict(
                anchor=anchor.name,
                processed=len(wave),
                verified=verified,
                core_hours=actual / 3600,
                projected_core_hours=projected,
                passed=len(wave) == WAVE and verified >= 23,
            )
        )
    accept = (
        all(r["passed"] for r in rows) and sum(r["projected_core_hours"] for r in rows) <= budget
    )
    write(output, [dict(**r, batch_passed=accept) for r in rows])
    return accept


def first(source, run):
    run.mkdir(exist_ok=True, parents=True)
    model = open_culture(source)
    anchors = []
    for i, (name, value) in enumerate(FIRST, 1):
        folder = run / "anchors" / f"{i:03d}_{name}"
        if not (folder / "design.tsv").exists():
            assert prepare_anchor(model, source, folder, name, value)
        anchors.append(folder)
    write(
        run / "input_receipt.tsv",
        [
            dict(source=str(p.relative_to(source)), sha256=digest(p))
            for p in [
                *sorted((source / "inputs").glob("*.tsv")),
                source / "build/culture.dylib",
                source / "F16_w1/baseline/best.tsv",
            ]
        ],
    )
    print("Four anchor replays, frozen seed manifests and binding checks passed", flush=True)
    accounting = run / "solver_recovery_cpu.tsv"
    overhead = (
        sum(float(r["uncredited_seconds"]) for r in read(accounting)) / 3600
        if accounting.exists()
        else 0
    )
    budget = 28 - overhead
    execute(source, anchors, WAVE, budget)
    if wave_gate(anchors, run / "first_wave_gate.tsv", budget):
        print("All first-wave quality and projected cost checks passed", flush=True)
        execute(source, anchors, TOTAL, budget)
    else:
        print("First-wave gate stopped further pairs", flush=True)
    write(run / "anchor_results.tsv", [summary(a) for a in anchors])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("run", type=Path)
    args = parser.parse_args()
    first(args.source.resolve(), args.run.resolve())

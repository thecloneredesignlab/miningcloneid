"""Constrained strict-inheritance fitting and pointwise profile verification."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import process_time
import numpy as np
from scipy.optimize import minimize, nnls
from model import Culture
from records import read, write, digest

AGREE = 0.10
STATIONARY = 0.22


def vector(a, r):
    return a.par.normal(np.array([float(r[k]) for k in a.par.names]))


def saved(a, r):
    return np.array([float(r["x_" + k]) for k in a.par.names])


def packed(a, x, prefix):
    return {prefix + k: repr(float(v)) for k, v in zip(a.par.names, x)}


def fit(a, start, n, w, fixed, label, *, coordinate_scales=None, max_iterations=155):
    begin = process_time()
    x = start.copy()
    for k, v in fixed.items():
        x[k] = v
    free = np.array([i for i in range(len(x)) if i not in fixed])
    actual = x.copy()
    scales = np.ones(len(free)) if coordinate_scales is None else coordinate_scales[free]
    upper = 1.0 / scales

    def expand(u):
        z = actual.copy()
        z[free] = np.where(u == upper, 1.0, u * scales)
        return z

    margins = a.supply(x)[0]
    selected = set(np.where(margins < 0.035)[0])
    best = None
    calls = 0

    def fun(u):
        nonlocal calls, best
        z = expand(u)
        f, g = a.evaluate(z, n, w, True)
        calls += 1
        if np.isfinite(f) and (best is None or f < best[0]) and min(a.supply(z)[0]) >= 0:
            best = f, z.copy()
        return f / 38, g[free] * scales / 38

    msg = ""
    for rep in range(7):
        pick = np.array(sorted(selected), dtype=int)
        con = []
        if len(pick):
            con = [
                dict(
                    type="ineq",
                    fun=lambda u: a.supply(expand(u))[0][pick] - 1e-9,
                    jac=lambda u: a.supply(expand(u), pick)[1][:, free] * scales,
                )
            ]
        res = minimize(
            fun,
            x[free] / scales,
            jac=True,
            method="SLSQP",
            bounds=[(0.0, bound) for bound in upper],
            constraints=con,
            options=dict(ftol=3e-11, maxiter=max_iterations),
        )
        x = expand(np.clip(res.x, 0, upper))
        m = a.supply(x)[0]
        f, _ = a.evaluate(x, n, w)
        if m.min() >= 0 and (best is None or f < best[0]):
            best = f, x.copy()
        msg = str(res.message)
        new = set(np.where(m < 0)[0]) - selected
        if not new:
            if coordinate_scales is not None and res.status == 9 and rep == 0:
                # Continue the same start with a fresh Hessian after an iteration cap.
                # The best feasible endpoint remains available for final verification.
                if best is not None:
                    x = best[1]
                continue
            break
        selected.update(new)
    if best is not None:
        x = best[1]
    f, d = a.evaluate(x, n, w)
    replay, g = a.evaluate(x, n, w, True)
    m = a.supply(x)[0]
    pick = np.where(m <= 5e-7)[0]
    normals = list(a.supply(x, pick)[1][:, free])
    faces = []
    for i, k in enumerate(free):
        if x[k] < 5e-7 or x[k] > 1 - 5e-7:
            s = 1 if x[k] < 0.5 else -1
            normal = np.zeros(len(free))
            normal[i] = s
            normals.append(normal)
            faces.append(a.par.names[k] + (" lower" if s == 1 else " upper"))
    try:
        residual = (
            nnls(np.array(normals).T, g[free], maxiter=4000)[1]
            if normals
            else np.linalg.norm(g[free])
        )
    except RuntimeError:
        residual = np.inf
    qual = min(m) >= 0 and abs(f - replay) < 1e-7 and residual <= STATIONARY
    return dict(
        start=label,
        loss=f,
        margin=min(m),
        kkt=residual,
        qualified=bool(qual),
        calls=calls,
        cpu=process_time() - begin,
        message=msg,
        faces="|".join(faces),
        **d["parts"],
        **packed(a, actual, "start_"),
        **packed(a, x, "x_"),
    )


def selected(rows):
    feasible = [r for r in rows if float(r["margin"]) >= 0]
    if not feasible:
        return None, False
    low = min(feasible, key=lambda r: float(r["loss"]))
    close = [
        r
        for r in feasible
        if str(r["qualified"]) == "True" and float(r["loss"]) - float(low["loss"]) <= AGREE
    ]
    keys = [k for k in low if k.startswith("start_")]
    for i, r in enumerate(close):
        for s in close[:i]:
            if max(abs(float(r[k]) - float(s[k])) for k in keys) > 1e-4:
                if str(low["qualified"]) == "True":
                    return low, True
    return low, False


def arm(run, n, w):
    return run / f"F{n}_w{w:g}"


def worker(args):
    run, n, w, name = args
    run = Path(run)
    d = run / "inputs"
    out = arm(run, n, w)
    a = Culture(d, run / "build/culture.dylib")
    bank = read(d / "starts.tsv")
    report = out / name
    report.mkdir(exist_ok=True, parents=True)
    base = a.par.anchor
    if name == "baseline":
        candidates = [("V4 endpoint", base)]
        candidates.extend(
            (r["attempt"], vector(a, r))
            for r in bank
            if r["parameter"] in ("gamma_growth", "buffer_beta", "p_misseg")
            and 0.025 < max(abs(vector(a, r) - base)) < 0.4
        )
        chosen = [candidates[0]]
        for label, v in sorted(candidates[1:], key=lambda v: -np.linalg.norm(v[1] - base)):
            if min(np.linalg.norm(u - v) for _, u in chosen) > 0.15:
                chosen.append((label, v))
            if len(chosen) == 3:
                break
        previous = arm(run, n, 1) if w != 1 else arm(run, 16, 1) if n == 20 else None
        if previous and (previous / "baseline/best.tsv").exists():
            chosen.append(
                ("Previous conditional fit", saved(a, read(previous / "baseline/best.tsv")[0]))
            )
        rows = []
        path = report / "attempts.tsv"
        if path.exists():
            rows = read(path)
        for label, x in chosen:
            if any(r["start"] == label for r in rows):
                continue
            rows.append(fit(a, x, n, w, {}, label))
            write(path, rows)
        low, ok = selected(rows)
        if not ok:
            for j, (_, v) in enumerate(chosen):
                label = f"Baseline reserve {j}"
                if any(r["start"] == label for r in rows):
                    continue
                start = 0.92 * saved(a, low) + 0.08 * v if low else v
                rows.append(fit(a, start, n, w, {}, label))
                write(path, rows)
                low, ok = selected(rows)
                if ok:
                    break
        if not ok:
            raise ValueError("Unrestricted baseline failed verification")
        write(report / "best.tsv", [low])
        return name
    idx = a.par.indices[name]
    b = saved(a, read(out / "baseline/best.tsv")[0])
    grid = [r for r in read(d / "grid.tsv") if r["parameter"] == name]
    points = {}
    for r in grid:
        t = float(r["normalized"])
        points[t] = r
    vals = sorted(points)
    pool = {}
    summary = []

    def make(t, rev):
        r = points[t]
        target = float(r["value"])
        i = vals.index(t)
        path = report / f"point_{i:02d}.tsv"
        if "rules out" in r["feasibility_evidence"]:
            return
        fixed = {idx: t}
        if t == 0.0 and idx in (2, 6):
            fixed[idx + 1] = b[idx + 1]

        def clamp(v):
            v = v.copy()
            for q, z in fixed.items():
                v[q] = z
            return v

        existing = read(path) if path.exists() else []
        if existing:
            pool[t] = selected(existing)[0]
        stage = "reverse" if rev else "forward"
        if any(row["start"].startswith(stage) for row in existing):
            return
        side = sorted((q for q in pool if q != t and pool[q]), key=lambda q: abs(q - t))
        old = [
            q
            for q in bank
            if q["parameter"] == name
            and abs(float(q["value"]) - target) <= max(1e-15, abs(target) * 1e-10)
        ]
        options = [
            ("V4 matched endpoint", vector(a, q))
            for q in sorted(old, key=lambda q: float(q["loss"]))
        ]
        if n == 20 and w == 1:
            prior_path = arm(run, 16, 1) / name / f"point_{i:02d}.tsv"
            if prior_path.exists():
                linked, _ = selected(read(prior_path))
                if linked:
                    options.insert(0, ("F16 matched endpoint", saved(a, linked)))
        want = [q for q in side if (q < t if rev else q > t)]
        neighbors = [(f"neighbor {q:.8g}", saved(a, pool[q])) for q in (want or side)]
        candidates = (
            neighbors + options + [("unrestricted", b)]
            if rev
            else options + neighbors + [("unrestricted", b)]
        )
        prior = [np.array([float(q["start_" + k]) for k in a.par.names]) for q in existing]
        candidates += [
            ("perturbed nuisance", np.clip(b + np.eye(len(b))[16] * 0.04, 0, 1)),
            ("interior", 0.98 * b + 0.01),
        ]
        for label, v in candidates:
            start = clamp(v)
            if any(max(abs(u - start)) <= 1e-4 for u in prior):
                continue
            row = fit(a, start, n, w, fixed, stage + " " + label)
            existing.append(row)
            write(path, existing)
            break
        pool[t] = selected(existing)[0] if existing else None

    for rev, order in [(False, vals[::-1]), (True, vals)]:
        for t in order:
            make(t, rev)
    for i, t in enumerate(vals):
        path = report / f"point_{i:02d}.tsv"
        r = points[t]
        rows = read(path) if path.exists() else []
        low, ok = selected(rows)
        if rows and not ok and low:
            fixed = {idx: t}
            if t == 0 and idx in (2, 6):
                fixed[idx + 1] = b[idx + 1]
            for j, dist in enumerate([0.025, -0.05]):
                label = f"reserve {j}"
                if not any(row["start"] == label for row in rows):
                    v = saved(a, low)
                    v[16] = np.clip(v[16] + dist, 0, 1)
                    rows.append(fit(a, v, n, w, fixed, label))
                    write(path, rows)
                low, ok = selected(rows)
                if ok:
                    break
        status = (
            "verified"
            if ok
            else (
                "provisional"
                if low
                else (
                    "supply excluded" if "rules out" in r["feasibility_evidence"] else "unresolved"
                )
            )
        )
        summary.append(
            dict(
                parameter=name,
                value=r["value"],
                normalized=t,
                status=status,
                loss=low["loss"] if low else "",
                V4_status=r["status"],
                V4_rise=r["rise"],
                attempts=len(rows),
                kkt=low["kkt"] if low else "",
                faces=low["faces"] if low else "",
            )
        )
    write(report / "grid.tsv", summary)
    return name


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run", type=Path)
    ap.add_argument("n", type=int)
    ap.add_argument("--weight", type=float, default=1)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--baseline-only", action="store_true")
    a = ap.parse_args()
    r = a.run.resolve()
    if not all(row["passed"] == "True" for row in read(r / "validation.tsv")):
        raise ValueError("Interface gate failed")
    if a.n == 20:
        f = arm(r, 16, 1)
        if digest(f / "predictions.tsv") != read(f / "holdout_receipt.tsv")[0]["sha256"]:
            raise ValueError(
                "The four held-out predictions must be sealed before the twenty-sample fit"
            )
    worker((r, a.n, a.weight, "baseline"))
    if a.baseline_only:
        return
    names = [v["parameter"] for v in read(r / "inputs/parameters.tsv")][:14]
    with ProcessPoolExecutor(max_workers=a.jobs) as pool:
        for name in pool.map(worker, [(r, a.n, a.weight, k) for k in names]):
            print(name, "finished", flush=True)


if __name__ == "__main__":
    main()

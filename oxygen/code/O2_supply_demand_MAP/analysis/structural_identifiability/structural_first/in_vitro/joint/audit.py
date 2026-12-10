"""Independent distribution scoring, conditional predictions, and baseline reconciliation."""

import argparse
from pathlib import Path
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.special import gammaln, xlogy
from scipy.stats import betabinom, norm
from model import Culture, WIDTH, FLOOR
from records import read, write, digest
from fit import arm, fit, saved, selected


def independent(a, x, n, w, d):
    p, _ = a.par.unpack(x)
    residual = np.log(np.maximum(d["visible"], 1)) - a.y
    q = 0.0
    ld = 0.0
    for idx in np.unique(a.group):
        use = a.group == idx
        days = a.days[use]
        cov = p[54] ** abs(days[:, None] - days[None, :])
        cf = cho_factor(cov, lower=True)
        ld += 2 * np.log(np.diag(cf[0])).sum()
        y = residual[use]
        q += y @ cho_solve(cf, y)
    count = len(a.y) * np.log(q * 0.5) + ld
    pdead = d["conditional"]
    kap = 10 ** p[-1]
    k = a.dead
    m = a.eligible
    dev = (
        xlogy(k, k / m)
        + xlogy(m - k, 1 - k / m)
        + gammaln(m + 1)
        - gammaln(k + 1)
        - gammaln(m - k + 1)
    )
    death = 2 * (dev - betabinom.logpmf(k, m, pdead * kap, (1 - pdead) * kap)).sum()
    h = a.kary
    kary = 2 * np.sum(xlogy(h, h / h.sum(axis=1, keepdims=True)) - xlogy(h, d["kary"]))
    K = norm.pdf(a.grid[:, None], loc=np.arange(22, 155) / 22, scale=WIDTH)
    curves = (K @ d["frac"][len(a.kr) :].T).T
    curves /= curves.sum(axis=1, keepdims=True)
    take = [i for i, r in enumerate(a.flows) if n == 20 or n == 16 and r["series"] == "linked"]
    per = (xlogy(a.mass, a.mass) - xlogy(a.mass, np.maximum(curves, FLOOR * a.step))).sum(axis=1)
    return dict(count=count, death=death, kary=kary, flow=w * sum(per[take]))


def baseline(run, n, w):
    a = Culture(run / "inputs", run / "build/culture.dylib")
    folder = arm(run, n, w)
    base = folder / "baseline"
    path = base / "attempts.tsv"
    rows = read(path)
    low, ok = selected(rows)
    if not ok:
        raise ValueError("Unverified baseline")
    initial = float(low["loss"])
    repairs = []
    for pname in a.par.names[:14]:
        gr = read(folder / pname / "grid.tsv")
        for i, r in enumerate(gr):
            if r["loss"] and float(r["loss"]) < initial - 1e-6:
                old = read(folder / pname / f"point_{i:02d}.tsv")
                best, _ = selected(old)
                repairs.append((float(best["loss"]), pname, i, saved(a, best)))
    for _, pname, i, x in sorted(repairs, key=lambda q: q[0]):
        if _ >= float(low["loss"]) - 1e-6:
            continue
        label = f"Release {pname} {i}"
        for j, v in enumerate([x, np.clip(x + np.eye(len(x))[16] * 0.01, 0, 1)]):
            if not any(z["start"] == label + str(j) for z in rows):
                rows.append(fit(a, v, n, w, {}, label + str(j)))
        write(path, rows)
        low, ok = selected(rows)
    if not ok:
        raise ValueError("Repaired baseline failed verification")
    write(base / "best.tsv", [low])
    return a, folder, low


def stage(run, n, w):
    recover_lowest(run, n, w)
    a, folder, low = baseline(run, n, w)
    base = saved(a, low)
    receipt = []
    prediction = []
    grid = []
    components = []

    def audit_point(x, label, expected):
        cost, d = a.evaluate(x, n, w)
        parts = independent(a, x, n, w, d)
        err = max(abs(d["parts"][k] - v) for k, v in parts.items())
        receipt.append(
            dict(
                point=label,
                loss=cost,
                independent_loss=sum(parts.values()),
                max_component_difference=err,
                margin=min(a.supply(x)[0]),
                stored_error=abs(cost - expected),
            )
        )
        if max(err, abs(cost - expected)) > 1e-6 or receipt[-1]["margin"] < 0:
            raise ValueError(label + " replay failed")
        return d

    d = audit_point(base, "unrestricted", float(low["loss"]))
    for i, f in enumerate(a.flows):
        used = n == 20 or f["series"] == "linked"
        for k, g in enumerate(a.grid):
            prediction.append(
                dict(
                    sample=f["sample"],
                    event=f["event"],
                    series=f["series"],
                    in_score=used,
                    ploidy=g,
                    observed_mass=a.mass[i, k],
                    predicted_mass=d["profiles"][i, k],
                    sample_KL=d["per"][i],
                )
            )
    frozen = folder / "holdout_receipt.tsv"
    prior = read(frozen)[0]["sha256"] if n == 16 and frozen.exists() else ""
    if prior:
        trial = folder / "prediction_replay.tsv"
        write(trial, prediction)
        if digest(trial) != prior or digest(folder / "predictions.tsv") != prior:
            raise ValueError("The sealed held-out predictions changed in replay")
    else:
        write(folder / "predictions.tsv", prediction)
    write(
        folder / "estimates.tsv",
        [
            dict(parameter=k, natural=v, normalized=t, V4=a.par.reference[s])
            for k, s, v, t in zip(
                a.par.names, a.par.slots, a.par.unpack(base)[0][a.par.slots], base
            )
        ],
    )
    for name in a.par.names[:14]:
        for i, r in enumerate(read(folder / name / "grid.tsv")):
            rise = ""
            if r["loss"]:
                best, ok = selected(read(folder / name / f"point_{i:02d}.tsv"))
                dd = audit_point(saved(a, best), f"{name}[{i}]", float(r["loss"]))
                rise = float(r["loss"]) - float(low["loss"])
                if rise < -1e-6:
                    raise ValueError("Nesting failure")
                components.append(
                    dict(
                        parameter=name,
                        value=r["value"],
                        **dd["parts"],
                        **{v["sample"]: s for v, s in zip(a.flows, dd["per"])},
                    )
                )
            grid.append(dict(**r, rise=rise, baseline=low["loss"]))
    write(folder / "profile_summary.tsv", grid)
    write(folder / "profile_components.tsv", components)
    write(folder / "replay.tsv", receipt)
    if n == 16 and not prior:
        write(
            folder / "holdout_receipt.tsv",
            [
                dict(
                    file="predictions.tsv",
                    sha256=digest(folder / "predictions.tsv"),
                    withheld_samples=4,
                    rule="Freeze predictions before fitting the four additional profiles",
                    baseline=low["loss"],
                )
            ],
        )
    print(n, w, "replayed", len(receipt), "points", flush=True)


def recover_lowest(run, n, w):
    """Test an unreplicated low basin from offset observation coordinates."""
    a = Culture(run / "inputs", run / "build/culture.dylib")
    folder = arm(run, n, w)
    for name in a.par.names[:14]:
        path = folder / name / "grid.tsv"
        grid = read(path)
        changed = False
        for i, r in enumerate(grid):
            if r["status"] != "provisional":
                continue
            pt = folder / name / f"point_{i:02d}.tsv"
            rows = read(pt)
            best, ok = selected(rows)
            idx = a.par.indices[name]
            t = float(r["normalized"])
            start = saved(a, best)
            fixed = {idx: t}
            if t == 0 and idx in (2, 6):
                fixed[idx + 1] = start[idx + 1]
            for j in (17, 19):
                label = "Low-basin replay start " + a.par.names[j]
                if ok or any(z["start"] == label for z in rows):
                    continue
                x = start.copy()
                x[j] += 0.005 if x[j] < 0.5 else -0.005
                rows.append(fit(a, x, n, w, fixed, label))
                write(pt, rows)
                best, ok = selected(rows)
            r.update(
                status="verified" if ok else "provisional",
                loss=best["loss"],
                attempts=len(rows),
                kkt=best["kkt"],
                faces=best["faces"],
            )
            changed = True
        if changed:
            write(path, grid)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run", type=Path)
    ap.add_argument("n", type=int)
    ap.add_argument("--weight", type=float, default=1)
    a = ap.parse_args()
    stage(a.run, a.n, a.weight)

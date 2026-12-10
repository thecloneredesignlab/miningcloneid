"""Check feasible coordinate directions of baseline and exact-zero minima."""

import argparse
from pathlib import Path
import numpy as np
from records import read, write
from model import Culture
from fit import arm, selected, saved


def check(run, n):
    a = Culture(run / "inputs", run / "build/culture.dylib")
    folder = arm(run, n, 1)
    candidates = [("baseline", read(folder / "baseline/best.tsv")[0], set())]
    for name, inactive in [("p_misseg", "k_o_mis"), ("buffer_beta", "buffer_n_exp")]:
        points = read(folder / name / "grid.tsv")
        i = next(i for i, r in enumerate(points) if float(r["value"]) == 0)
        best, _ = selected(read(folder / name / f"point_{i:02d}.tsv"))
        candidates.append((name + " exact zero", best, {name, inactive}))
    rows = []
    for kind, r, fix in candidates:
        x = saved(a, r)
        f, _ = a.evaluate(x, n)
        g = a.evaluate(x, n, gradient=True)[1]
        directions = []
        for j, name in enumerate(a.par.names):
            if name in fix:
                continue
            v = np.eye(len(x))[j]
            for sign in [-1, 1]:
                directions.append((name, sign, sign * v))
        free = np.array(
            [j for j, name in enumerate(a.par.names) if name not in fix and 5e-7 < x[j] < 1 - 5e-7]
        )
        picks = np.where(a.supply(x)[0] < 5e-7)[0]
        normals = a.supply(x, picks)[1][:, free]
        tangent = -g[free]
        if len(normals):
            tangent -= normals.T @ np.linalg.lstsq(normals.T, tangent, rcond=1e-10)[0]
        v = np.zeros(len(x))
        v[free] = tangent / max(np.linalg.norm(tangent), 1e-15)
        directions.append(("projected gradient", 1, v))
        for name, s, v in directions:
            for step in (1e-5, 1e-4):
                y = x + step * v
                feasible = min(y) >= 0 and max(y) <= 1 and min(a.supply(y)[0]) >= 0
                delta = a.evaluate(y, n)[0] - f if feasible else ""
                rows.append(
                    dict(
                        target=kind,
                        direction=name,
                        sign=s,
                        step=step,
                        feasible=feasible,
                        change=delta,
                    )
                )
    write(folder / "local_directions.tsv", rows)
    if any(r["feasible"] and r["change"] < -0.10 for r in rows):
        raise ValueError("Material local descent")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run", type=Path)
    ap.add_argument("n", type=int)
    a = ap.parse_args()
    check(a.run, a.n)

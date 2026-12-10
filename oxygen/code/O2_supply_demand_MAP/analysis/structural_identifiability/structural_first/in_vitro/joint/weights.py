"""Refit diagnostic profile points with half and double flow weights."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import argparse
import numpy as np
from model import Culture
from records import read, write
from fit import arm, saved, selected, fit, worker
from audit import independent


def chosen(rows):
    valid = [
        (i, r, float(r["rise"]) - float(r["V4_rise"]))
        for i, r in enumerate(rows)
        if r["status"] == r["V4_status"] == "verified" and r["V4_rise"]
    ]
    if not valid:
        return []
    call = {min(valid, key=lambda z: z[2])[0], max(valid, key=lambda z: z[2])[0]}
    call.update(
        i
        for i, r, _ in valid
        if r["parameter"] in ("p_misseg", "buffer_beta") and float(r["value"]) == 0
    )
    return sorted(call)


def run_point(task):
    run, n, w, name, i = task
    src = arm(run, n, 1)
    folder = arm(run, n, w)
    a = Culture(run / "inputs", run / "build/culture.dylib")
    srcgrid = read(src / name / "grid.tsv")
    r = srcgrid[i]
    b = saved(a, read(folder / "baseline/best.tsv")[0])
    idx = a.par.indices[name]
    t = float(r["normalized"])
    fixed = {idx: t}
    if t == 0 and idx in (2, 6):
        fixed[idx + 1] = b[idx + 1]
    primary, _ = selected(read(src / name / f"point_{i:02d}.tsv"))
    x = saved(a, primary)
    path = folder / name / f"point_{i:02d}.tsv"
    rows = read(path) if path.exists() else []
    for label, v in [
        ("primary unit-weight minimum", x),
        ("weight-specific baseline", b),
        ("nuisance perturbation", np.clip(x + np.eye(len(x))[16] * 0.035, 0, 1)),
    ]:
        if selected(rows)[1]:
            break
        if any(r["start"] == label for r in rows):
            continue
        rows.append(fit(a, v, n, w, fixed, label))
        write(path, rows)
        if selected(rows)[1]:
            break
    low, ok = selected(rows)
    for j in (17, 19):
        label = "Weight low-basin check " + a.par.names[j]
        if ok or not low or any(z["start"] == label for z in rows):
            continue
        v = saved(a, low)
        v[j] += 0.005 if v[j] < 0.5 else -0.005
        rows.append(fit(a, v, n, w, fixed, label))
        write(path, rows)
        low, ok = selected(rows)
    if low:
        xx = saved(a, low)
        _, d = a.evaluate(xx, n, w)
        ref = independent(a, xx, n, w, d)
        if abs(sum(ref.values()) - float(low["loss"])) > 1e-6:
            raise ValueError("Weight replay mismatch")
    return dict(
        parameter=name,
        index=i,
        value=r["value"],
        V4_rise=r["V4_rise"],
        verified=ok,
        loss=low["loss"] if low else "",
        weight=w,
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run", type=Path)
    ap.add_argument("n", type=int)
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    run = a.run.resolve()
    n = a.n
    src = arm(run, n, 1)
    grid = read(src / "profile_summary.tsv")
    for w in (0.5, 2.0):
        folder = arm(run, n, w)
        worker((run, n, w, "baseline"))
        tasks = []
        for name in dict.fromkeys(r["parameter"] for r in grid):
            rr = [v for v in grid if v["parameter"] == name]
            tasks.extend((run, n, w, name, i) for i in chosen(rr))
        with ProcessPoolExecutor(max_workers=a.jobs) as pool:
            res = list(pool.map(run_point, tasks))
        model = Culture(run / "inputs", run / "build/culture.dylib")
        bf = folder / "baseline/attempts.tsv"
        br = read(bf)
        base, ok = selected(br)
        for r in sorted(res, key=lambda z: float(z["loss"] or "inf")):
            if not r["loss"] or float(r["loss"]) >= float(base["loss"]) - 1e-6:
                continue
            old, _ = selected(read(folder / r["parameter"] / f"point_{r['index']:02d}.tsv"))
            x = saved(model, old)
            for k in [0, 0.015]:
                br.append(
                    fit(
                        model,
                        np.clip(x + np.eye(len(x))[16] * k, 0, 1),
                        n,
                        w,
                        {},
                        "Released " + r["parameter"] + str(k),
                    )
                )
            write(bf, br)
            base, ok = selected(br)
        if not ok:
            raise ValueError("Weight baseline failed replication")
        write(folder / "baseline/best.tsv", [base])
        for r in res:
            r["rise"] = float(r["loss"]) - float(base["loss"]) if r["loss"] else ""
            r["difference_from_V4"] = float(r["rise"]) - float(r["V4_rise"]) if r["loss"] else ""
        write(folder / "weight_review.tsv", res)
        print("Weight sensitivity", n, w, len(res), flush=True)


if __name__ == "__main__":
    main()

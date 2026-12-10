"""Check the isolated input bundle, historical replay and independent flow operator."""

import argparse
from pathlib import Path
import numpy as np
from scipy.stats import norm
from scipy.special import xlogy, betaln
from model import Culture, WIDTH, FLOOR
from records import read, write, digest


def validate(run):
    d = run / "inputs"
    a = Culture(d, run / "build" / "culture.dylib")
    x = a.par.anchor
    rows = []

    def check(label, error, limit):
        rows.append(dict(check=label, error=error, tolerance=limit, passed=bool(error <= limit)))

    for r in read(d / "checksums.tsv"):
        check("SHA256 " + r["file"], int(digest(d / r["file"]) != r["sha256"]), 0)
    ref = read(d / "baseline.tsv")[0]
    loss, v = a.evaluate(x, 0)
    check("V4 total", abs(loss - float(ref["loss"])), 1e-7)
    for k in ("count", "death", "kary"):
        check("V4 " + k, abs(v["parts"][k] - float(ref[k + "_component"])), 1e-7)
    check("V4 profiled count sigma", abs(v["parts"]["sigma"] - float(ref["sigma"])), 1e-9)
    signals = {}
    for e, y in zip(a.events, v["visible"]):
        signals["C|" + e] = y
    for i, y in zip(a.dr, v["reference"]):
        signals["D|" + a.events[i]] = y
    for i, vec in zip(a.kr, v["kary"]):
        for n, y in enumerate(vec, 22):
            signals[f"K|{a.events[i]}|{n}"] = y
    errs = {}
    for r in read(d / "signals.tsv"):
        k = r["output"]
        y = float(r["native_diamond"])
        errs.setdefault(k[0], []).append(abs(signals[k] - y) / max(1, abs(y)))
    for k, e in errs.items():
        check("V4 " + k + " coordinate replay", max(e), 1e-9)
    m, _ = a.supply(x)
    refm = [float(r["native_relative"]) for r in read(d / "supplies.tsv")]
    check("110 donor margins", max(abs(m - refm) / np.maximum(1, abs(np.array(refm)))), 1e-8)
    exact = norm.pdf(a.grid[:, None], loc=np.arange(22, 155) / 22, scale=WIDTH)
    predicted = np.stack([exact @ f for f in v["frac"][len(a.kr) :]])
    predicted /= predicted.sum(axis=1, keepdims=True)
    check("4000 independent Gaussian mass bins", np.max(abs(predicted - v["profiles"])), 1e-12)
    check("20 observed unit masses", np.max(abs(a.mass.sum(axis=1) - 1)), 1e-12)
    check("20 predicted unit masses", np.max(abs(predicted.sum(axis=1) - 1)), 1e-12)
    check("200 ordered equally spaced grid coordinates", max(abs(np.diff(a.grid) - a.step)), 1e-12)
    for n in [16, 20]:
        lossn, details = a.evaluate(x, n)
        want = [i for i, r in enumerate(a.flows) if n == 20 or r["series"] == "linked"]
        kl = sum(
            sum(
                xlogy(a.mass[i], a.mass[i])
                - a.mass[i] * np.log(np.maximum(predicted[i], FLOOR * a.step))
            )
            for i in want
        )
        check(f"F{n} independent objective increment", abs(lossn - loss - kl), 1e-8)
    mid = 0.96 * x + 0.04 * 0.5
    additional = np.array([r["series"] == "additional" for r in a.flows])
    f16, g16 = a.evaluate(mid, 16, gradient=True)
    f20 = a.evaluate(mid, 20)[0]
    original = a.mass.copy()
    a.mass[additional] = a.mass[additional, ::-1].copy()
    other, other_g = a.evaluate(mid, 16, gradient=True)
    check(
        "Withheld curve replacement leaves F16 objective and all gradients unchanged",
        max(abs(other - f16), max(abs(other_g - g16))),
        1e-12,
    )
    check(
        "F20 objective responds to replacement of the same four curves",
        int(abs(a.evaluate(mid, 20)[0] - f20) < 1e-6),
        0,
    )
    a.mass = original
    for n in (0, 16, 20):
        _, g = a.evaluate(mid, n, gradient=True)
        fd = []
        for i in range(len(mid)):
            dx = np.zeros_like(mid)
            dx[i] = 1e-5
            fd.append((a.evaluate(mid + dx, n)[0] - a.evaluate(mid - dx, n)[0]) / (2e-5))
        check(f"F{n} full scaled gradient", max(abs(g - fd) / np.maximum(1, abs(g))), 3e-4)
    for i, h in [(2, 3), (6, 7)]:
        t = mid.copy()
        t[i] = 0
        s, v1 = a.evaluate(t, 20)
        t[h] = 1
        ss, v2 = a.evaluate(t, 20)
        check(
            "Exact zero " + a.par.names[i],
            max(abs(s - ss), np.max(abs(v1["profiles"] - v2["profiles"]))),
            1e-8,
        )
    write(run / "validation.tsv", rows)
    for r in rows:
        if not r["passed"]:
            print(r, flush=True)
    if not all(r["passed"] for r in rows):
        raise SystemExit("Interface or replay gate failed")
    print(f"{len(rows)} checks passed; baseline {loss:.12f}", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run", type=Path)
    validate(ap.parse_args().run)

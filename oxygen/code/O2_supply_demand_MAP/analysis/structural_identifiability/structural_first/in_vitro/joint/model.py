"""Independent culture calendar, native propagation and flow-inclusive scoring."""

import ctypes as C
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.special import betaln, digamma, expit, xlogy
from records import read

EPS = 1e-12
N = 133
WIDTH = 2 * (8.5 - 0.5) / 199
FLOOR = 1e-12
FD = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
FI = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")


def ints(a):
    return np.ascontiguousarray(a, dtype=np.int32)


def canonical(s):
    return s.replace("SUM159_NLS", "SUM-159_NLS")


class Parameters:
    def __init__(self, data):
        terms = read(data / "parameters.tsv")
        self.names = [r["parameter"] for r in terms]
        self.slots = np.array([int(r["native_slot"]) for r in terms])
        self.reference = np.array([float(r["value"]) for r in read(data / "native_vector.tsv")])
        self.lo = np.array([float(r["lower"]) for r in terms])
        self.hi = np.array([float(r["upper"]) for r in terms])
        self.log = np.array([i in (0, 1, 3, 4, 7, 8, 10, 12) for i in range(len(terms))])
        self.zero = np.array([i in (2, 6) for i in range(len(terms))])
        self.scale = np.ones(len(terms))
        self.scale[[2, 6]] = [0.005, 0.01]
        self.bottom = self.encode(self.lo)
        self.span = self.encode(self.hi) - self.bottom
        self.anchor = self.normal(self.reference[self.slots])
        self.indices = {s: i for i, s in enumerate(self.names)}

    def encode(self, natural):
        z = np.array(natural, dtype=float)
        z[self.log] = np.log(z[self.log])
        z[self.zero] = np.log1p(z[self.zero] / self.scale[self.zero])
        return z

    def normal(self, natural):
        return np.clip((self.encode(natural) - self.bottom) / self.span, 0.0, 1.0)

    def unpack(self, x):
        z = self.bottom + self.span * x
        z[self.log] = np.exp(z[self.log])
        z[self.zero] = self.scale[self.zero] * np.expm1(z[self.zero])
        z = np.where(x == 0.0, self.lo, np.where(x == 1.0, self.hi, z))
        jac = self.span.copy()
        jac[self.log] *= z[self.log]
        jac[self.zero] *= self.scale[self.zero] + z[self.zero]
        p = self.reference.copy()
        p[self.slots] = z
        p[16:18] = p[14:16]
        return p, jac

    def pullback(self, g, jac):
        a = g[..., self.slots].copy()
        a[..., 14:16] += g[..., 16:18]
        return a * jac


class Culture:
    def __init__(self, data, library):
        self.data = Path(data)
        self.par = Parameters(self.data)
        self.lib = C.CDLL(str(Path(library).resolve()))
        h = C.c_void_p
        i = C.c_int

        def bind(name, args, result=i):
            fun = getattr(self.lib, name)
            fun.argtypes = args
            fun.restype = result

        bind("ols_design", [i, i, i, FD, FI, FD, i, FI, FD, FD], h)
        bind("ols_destroy", [h], None)
        bind("ols_nconstraints", [h])
        bind("extension_keep_original_supply", [h, i])
        bind("extension_readouts", [h, FD, i, FI, FD, FD])
        bind(
            "extension_deviance_adjoint", [h, FD, i, FI, FD, FD, i, FI, FI, FI, FD, C.c_double, FD]
        )
        bind("ols_supply", [h, FD, i, FD, i, h, h])
        bind("ar1_count_loss", [h, FD, i, FI, FI, FI, FD, FD, h])
        graph = read(self.data / "passages.tsv")
        pi = {r["passage_id"]: j for j, r in enumerate(graph)}
        rows = read(self.data / "events.tsv")
        counts = sorted(
            (r for r in rows if r["modality"] == "corrected_count"),
            key=lambda r: (pi[r["passage"]], float(r["model_day"])),
        )
        self.events = [r["event"] for r in counts]
        self.event_index = {s: i for i, s in enumerate(self.events)}
        self.idx = ints(range(len(counts)))
        self.days = ints([float(r["model_day"]) for r in counts])
        self.group = ints([pi[r["passage"]] for r in counts])
        self.prev = ints(
            [i - 1 if i and self.group[i] == self.group[i - 1] else -1 for i in self.idx]
        )
        self.gap = ints(
            [self.days[i] - self.days[j] if j >= 0 else 0 for i, j in enumerate(self.prev)]
        )
        assert all(self.gap[self.prev >= 0] > 0)
        specimens = {
            (r["readout"], canonical(r["confirmed_event_id"])): r
            for r in read(self.data / "specimens.tsv")
            if r["confirmed_event_id"]
        }
        self.y = np.log(
            [float(specimens["corrected_count", s]["measurement_value"]) for s in self.events]
        )
        de = [r for r in rows if r["modality"] == "death_fraction"]
        self.dr = ints([self.event_index[r["event"]] for r in de])
        self.dead = np.array(
            [float(specimens["death_fraction", r["event"]]["numerator"]) for r in de]
        )
        self.eligible = np.array([float(r["denominator"]) for r in de])
        cells = defaultdict(list)
        for r in read(self.data / "cells.tsv"):
            cells[canonical(r["assay_origin_id"])].append(int(r["observed_N_22_autosomes"]) - 22)

        def hist(e):
            return np.bincount(cells[e], minlength=N)

        kr = [r for r in rows if r["modality"] == "karyotype"]
        self.kr = ints([self.event_index[r["event"]] for r in kr])
        self.kary = np.array([hist(r["event"]) for r in kr], dtype=float)
        assert self.kary.sum() == 104 and len(counts) == 225 and len(de) == 195
        proxy = np.array([hist(f"SUM-159_NLS_{c}_MRCA_harvest") / 20.0 for c in ("2N", "4N")])
        assert np.allclose(proxy.sum(axis=1), 1)
        oxy = sorted({float(r["oxygen_pct"]) for r in graph})
        age = np.zeros(len(graph), dtype=int)
        tick = 20 * self.days
        for group, t in zip(self.group, tick):
            age[group] = max(age[group], t)
        meta = []
        for k, r in enumerate(graph):
            parent = pi.get(r["donor_passage"], -1)
            step = round(float(r["donor_model_day"] or 0) * 20)
            assert parent < k
            if parent >= 0:
                age[parent] = max(age[parent], step)
            meta.append(
                [oxy.index(float(r["oxygen_pct"])), int(r["cohort"] == "4N"), parent, step, 0, -1]
            )
        for k, a in enumerate(age):
            meta[k][4] = a
        sample = ints(np.column_stack((self.group, tick, self.idx)))
        self.handle = self.lib.ols_design(
            len(meta),
            len(oxy),
            len(counts),
            np.array(oxy),
            ints(meta),
            np.array([float(r["fixed_seed_live_objects"]) for r in graph]),
            len(counts),
            sample,
            np.ones(len(counts)),
            proxy,
        )
        assert self.handle and all("_A7K_" in r["passage_id"] for r in graph[-4:])
        assert (
            self.lib.extension_keep_original_supply(self.handle, 4)
            and self.lib.ols_nconstraints(self.handle) == 110
        )
        self.flows = read(self.data / "flow.tsv")
        self.fr = ints([self.event_index[r["event"]] for r in self.flows])
        grids = defaultdict(list)
        for r in read(self.data / "curves.tsv"):
            grids[r["sample"]].append(r)
        self.grid = np.array([float(v["ploidy"]) for v in grids[self.flows[0]["sample"]]])
        self.step = float(np.median(np.diff(self.grid)))
        self.kernel = np.exp(
            -0.5 * ((self.grid[None, :] - np.arange(22, 155)[:, None] / 22.0) / WIDTH) ** 2
        ) / (np.sqrt(2 * np.pi) * WIDTH)
        self.mass = np.array(
            [np.exp([float(v["log_density"]) for v in grids[r["sample"]]]) for r in self.flows]
        )
        self.mass /= self.mass.sum(axis=1, keepdims=True)
        assert (
            len(set(self.fr) & set(self.kr)) == 0
            and sum(r["series"] == "linked" for r in self.flows) == 16
        )
        self.flatrows = ints(np.r_[self.kr, self.fr])
        self.kconst = float(
            xlogy(self.kary, self.kary / self.kary.sum(axis=1, keepdims=True)).sum()
        )
        self.dconst = float(
            (
                xlogy(self.dead, self.dead / self.eligible)
                + xlogy(self.eligible - self.dead, 1 - self.dead / self.eligible)
            ).sum()
        )

    def __del__(self):
        if getattr(self, "handle", None):
            self.lib.ols_destroy(self.handle)

    def supply(self, x, picks=()):
        p, j = self.par.unpack(x)
        ids = ints(picks)
        m = np.empty(110)
        g = np.zeros((len(ids), 59))
        raw = np.zeros((len(ids), 54))
        if not self.lib.ols_supply(
            self.handle, p, 0, m, len(ids), ids.ctypes.data, raw.ctypes.data
        ):
            raise ArithmeticError("Invalid native donor propagation")
        g[:, :54] = raw
        return m, self.par.pullback(g, j)

    def evaluate(self, x, nflow, weight=1.0, gradient=False):
        p, j = self.par.unpack(x)
        return self.at_native(p, j, nflow, weight, gradient)

    def at_native(self, p, j, nflow, weight, gradient):
        if nflow not in (0, 16, 20):
            raise ValueError("Expected 0, 16 or 20 profiles")
        ar = np.empty(4)
        if not self.lib.ar1_count_loss(
            self.handle, p, len(self.idx), self.idx, self.prev, self.gap, self.y, ar, None
        ):
            raise ArithmeticError("Invalid native count score")
        channels = np.empty((3, len(self.idx)))
        states = np.empty((len(self.flatrows), N))
        if not self.lib.extension_readouts(
            self.handle, p, len(states), self.flatrows, channels, states
        ):
            raise ArithmeticError("Invalid readout")
        mass = states.sum(axis=1, keepdims=True)
        if np.min(mass) <= 0 or not np.all(np.isfinite(mass)):
            raise ArithmeticError("Empty live population")
        frac = states / mass
        kp = (1 - EPS) * frac[: len(self.kr)] + EPS / N
        kpart = 2 * (self.kconst - xlogy(self.kary, kp).sum())
        live, h, m = channels[:, self.dr]
        visible = channels.sum(axis=0) * 1e12
        residual = self.y[self.dr] - np.log(np.maximum(visible[self.dr], 1.0))
        a, l, q, lk = p[55:59]
        den = h + q * m + EPS
        other = live + (1 - q) * m + EPS
        prob = EPS + (1 - 2 * EPS) * expit(a + l * residual + np.log(den / other))
        kap = 10**lk
        aa = kap * prob
        bb = kap * (1 - prob)
        dd = self.dead
        nn = self.eligible
        dpart = 2 * (self.dconst + (betaln(aa, bb) - betaln(aa + dd, bb + nn - dd)).sum())
        cpart = len(self.idx) * np.log(ar[0])
        mix = frac[len(self.kr) :] @ self.kernel
        normal = mix.sum(axis=1, keepdims=True)
        fm = mix / normal
        safe = np.maximum(fm, FLOOR * self.step)
        per = (xlogy(self.mass, self.mass) - self.mass * np.log(safe)).sum(axis=1)
        active = np.array(
            [nflow == 20 or (nflow == 16 and r["series"] == "linked") for r in self.flows]
        )
        fp = weight * per[active].sum()
        parts = dict(
            count=cpart, death=dpart, kary=kpart, flow=fp, sigma=np.sqrt(ar[2] / len(self.idx))
        )
        total = cpart + dpart + kpart + fp
        details = dict(
            visible=visible,
            conditional=prob,
            reference=EPS + (1 - 2 * EPS) * expit(a + np.log(den / other)),
            kary=kp,
            profiles=fm,
            per=per,
            live=channels[0] * 1e12,
            frac=frac,
            parts=parts,
        )
        if not gradient:
            return total, details
        ga = digamma(aa) - digamma(aa + dd) + digamma(kap + nn) - digamma(kap)
        gb = digamma(bb) - digamma(bb + nn - dd) + digamma(kap + nn) - digamma(kap)
        dz = (ga - gb) * kap * (prob - EPS) * (1 - EPS - prob) / (1 - 2 * EPS)
        sh = -l * (visible[self.dr] > 1) / np.maximum(live + h + m, EPS)
        source = np.zeros_like(channels)
        source[:, self.dr] = (
            2 * dz * np.vstack([sh - 1 / other, sh + 1 / den, sh + q / den - (1 - q) / other])
        )
        gx = np.zeros_like(states)
        gx[: len(self.kr)] = -2 * (1 - EPS) * self.kary / kp
        u = np.zeros_like(fm)
        u[active] = -weight * self.mass[active] / safe[active] * (fm[active] > FLOOR * self.step)
        gx[len(self.kr) :] = ((u - (u * fm).sum(axis=1, keepdims=True)) / normal) @ self.kernel.T
        gx = (gx - (gx * frac).sum(axis=1, keepdims=True)) / mass
        g = np.zeros(59)
        ok = self.lib.extension_deviance_adjoint(
            self.handle,
            p,
            len(states),
            self.flatrows,
            source,
            np.ascontiguousarray(gx),
            len(self.idx),
            self.idx,
            self.prev,
            self.gap,
            self.y,
            ar[2],
            g[:55],
        )
        if not ok:
            raise ArithmeticError("Native adjoint failed")
        g[55:59] = 2 * np.array(
            [
                dz.sum(),
                dz @ residual,
                dz @ (m / den + m / other),
                np.log(10) * kap * (ga * prob + gb * (1 - prob)).sum(),
            ]
        )
        return total, self.par.pullback(g, j)

"""Bounded, donor-feasible restricted refits for V6 p_mis_base replicate 1488."""
from hashlib import sha256
from time import monotonic

import numpy as np
from scipy.optimize import minimize

from recover_bootstrap_pairs import active_distance
from review_support import refine_observation_block
from scan import (MATERIAL_SEPARATION, STATIONARY, apply_fixed, cpu, exact_margins,
                  fingerprint, independent_score, normalized_constraint, read, stationarity, write)
from v6_endpoint_hard_repair import PARAMETER, SAMPLE_HASH, SCHEDULE_HASH, SEED, VALUE, directional_receipt
from v6_pair_array import ArrayRefits


OBSERVATION = ("class_log_odds", "shared_count_loading", "misseg_dead_share", "log10_concentration")
ACTIVE_DONORS = np.array([8, 49])


def donor_derivative(model, conf, x, index):
    """Check the two active donor Jacobian entries separately from the objective."""
    p, trans = conf.unmap(x)
    m, jac = normalized_constraint(model, conf, p, trans, [index], ACTIVE_DONORS, [])
    h = 1e-6 if x[index] <= .5 else -1e-6
    vals = []
    for delta in (h, h / 2):
        y = x.copy()
        y[index] += delta
        q = conf.unmap(y)[0]
        if fingerprint(model, p) != fingerprint(model, q):
            return np.inf
        vals.append(exact_margins(model, q)[ACTIVE_DONORS])
    fd = (4 * (vals[1] - m) - (vals[0] - m)) / h
    return float(np.max(abs(fd - jac[:, 0]) / np.maximum(1., abs(jac[:, 0]))))


class ReferenceHardCaseRefits(ArrayRefits):
    """Use a different feasible start on each dispatch and keep native acceptance."""

    def __init__(self, anchor, task, original_rows):
        super().__init__(anchor, task["parameter"])
        assert task["parameter"] == PARAMETER and int(task["replicate"]) == 1488
        self.original = {r["attempt"]: r for r in original_rows}
        self.passed = False

    def preflight_gate(self, case):
        assert (case.seed, case.target, case.value) == (SEED, PARAMETER, VALUE)
        assert read(self.out / "observations_receipt.tsv")[0]["arrays_sha256"] == SAMPLE_HASH
        previous, = read(self.out / "route_pair.tsv")
        assert previous["status"] == "unresolved" and previous["reason"] == "restricted agreement"
        assert (int(previous["restricted_qualified_starts"]), int(previous["unrestricted_qualified_starts"])) == (1, 2)
        assert previous["observations_sha256"] == SAMPLE_HASH
        schedule = "".join(f"{self.model.slot_ids[i]}\t{int(d)}\t{int(p)}\t{int(g)}\n"
                           for i, d, p, g in zip(self.model.indices, self.model.days, self.model.previous,
                                                 self.model.gaps, strict=True))
        rows = []
        def record(attempt, check, value, passed):
            rows.append(dict(attempt=attempt, check=check, value=value, passed=bool(passed)))
        record("Frozen design", "Strict joint 225-event time schedule", sha256(schedule.encode()).hexdigest(),
               self.model.contract == "J" and self.model.variant == "primary" and self.model.cap == 0
               and sha256(schedule.encode()).hexdigest() == SCHEDULE_HASH
               and np.array_equal(self.model.model_ages, [4.] * 4))
        for suffix in ("r_reserve_5", "r_reserve_6", "u_reserve_3", "u_reserve_4"):
            row = self.original[f"{SEED}_{suffix}"]
            x = self.conf.vector(row)
            arm = row["arm"]
            fixed = self.conf.constraints(*case.fit_target(arm))
            assert np.array_equal(x, apply_fixed(x, fixed))
            p, trans = self.conf.unmap(x)
            independent_score(self.model, p, row)
            diag = stationarity(self.model, self.conf, x, fixed)
            margins = exact_margins(self.model, p)
            assert set(np.flatnonzero(margins <= 5e-7)) == set(ACTIVE_DONORS)
            # Replay native qualification at the same endpoint, with the actual archived start.
            metrics = dict(cpu_seconds=0., wall_seconds=0., calls=0, iterations=0, solver_rounds=0,
                           solver_message="Frozen control replay", observation_polish_steps=0)
            checked, _ = self.run.accept(x, self.run.start(row), fixed, *case.fit_target(arm),
                                         row["attempt"], row["source"], "audit", metrics, saved=row)
            expected = "provisional" if suffix == "r_reserve_6" else "qualified"
            record(suffix, "Independent native qualification and KKT replay", diag["norm"],
                   expected == checked["outcome"] == row["outcome"] and
                   abs(diag["norm"] - float(row["stationarity"])) < .0001)
            for name in ("misseg_dead_share", "shared_count_loading"):
                r = directional_receipt(self.model, self.conf, x, self.conf.idx[name], ACTIVE_DONORS)
                record(suffix, "Finite-difference objective: " + name, r["score_error"], r["passed"])
            # Choose the strongest free-coordinate Jacobian entry for each active donor.
            free = diag["active"]
            _, jac = normalized_constraint(self.model, self.conf, p, trans, free, ACTIVE_DONORS, [])
            for index in np.unique(free[np.argmax(abs(jac), axis=1)]):
                error = donor_derivative(self.model, self.conf, x, index)
                record(suffix, "Finite-difference donor 8/49: " + self.conf.names[index], error, error <= .001)
        write(self.out / "reference_hard_case_gate.tsv", rows)
        self.passed = all(r["passed"] for r in rows)
        return self.passed

    def _check_dispatch(self, case, arm, kind, step):
        assert self.passed and (case.seed, arm, kind) == (SEED, "restricted", "reserve")
        assert step in (6, 7)

    def candidates(self, case, arm, kind, step):
        self._check_dispatch(case, arm, kind, step)
        if self.current_start is not None:
            return self.current_start
        fixed = self.conf.constraints(PARAMETER, VALUE)
        good = self.conf.vector(self.original[f"{SEED}_r_reserve_5"])
        x = good.copy()
        if step == 6:
            # The count loading is interior and independent of live-cell supply.
            x[self.conf.idx["shared_count_loading"]] += .008
            label = "Qualified restricted mechanism state with a new count-loading start"
        else:
            x = self.conf.vector(self.original[f"{SEED}_r_reserve_6"])
            for name in OBSERVATION:
                x[self.conf.idx[name]] = good[self.conf.idx[name]]
            x[self.conf.idx["log10_concentration"]] -= .012
            label = "Alternative restricted mechanism state with a new observation start"
        x = apply_fixed(x, fixed)
        prior = [self.run.start(r) for r in read(self.out / "dispatches.tsv") if r["arm"] == arm]
        if ((x < 0).any() or (x > 1).any() or
                min(exact_margins(self.model, self.conf.unmap(x)[0])) < 0 or
                any(active_distance(self.conf, x, v, fixed) <= MATERIAL_SEPARATION for v in prior)):
            return None
        return label, x

    def optimize(self, case, arm, kind, step):
        """Solve the original joint problem with observation curvature and all donor constraints."""
        self._check_dispatch(case, arm, kind, step)
        start_cpu, wall = cpu(), monotonic()
        label = f"{SEED}_r_reserve_{step + 1}"
        assert not any(r["attempt"] == label for r in self.rows[SEED, arm])
        assert not self.ready(case, arm)
        source, start = self.candidates(case, arm, kind, step)
        model, conf = self.model, self.conf
        fixed = conf.constraints(PARAMETER, VALUE)
        free = np.array([i for i in range(len(start)) if i not in fixed])
        donors = np.arange(110)
        p, mapping = conf.unmap(start)
        initial = model.score(p, True)
        grad = conf.gradient(initial["gradient"], mapping)
        margins, jac = normalized_constraint(model, conf, p, mapping, free, donors, [])
        assert len(margins) == 110 and min(margins) >= 0
        scale = np.clip(1. / np.sqrt(np.maximum(1., abs(grad[free]))), .025, .5)
        # Supply is invariant to the observation parameters. Give these coordinates
        # their local curvature scale to avoid premature convergence on donor faces.
        for name in OBSERVATION:
            i = conf.idx[name]
            y = start.copy()
            h = 1e-6 if y[i] < .5 else -1e-6
            y[i] += h
            q, trans = conf.unmap(y)
            g = conf.gradient(model.score(q, True)["gradient"], trans)
            curvature = abs((g[i] - grad[i]) / h)
            scale[np.where(free == i)[0][0]] = np.clip(1. / np.sqrt(max(curvature, 1.)), 1e-4, .5)
        row_scale = 1. / np.maximum(.05, np.linalg.norm(jac * scale, axis=1))
        loss_scale = max(1., np.max(abs(grad[free] * scale)))
        floor = float(initial["loss"])
        point = start.copy()
        calls = 0

        def unpack(t):
            y = start.copy()
            y[free] = np.clip(start[free] + t * scale, 0., 1.)
            return y

        def objective(t):
            nonlocal calls, floor, point
            y = unpack(t)
            q, trans = conf.unmap(y)
            s = model.score(q, True)
            calls += 1
            if s["loss"] < floor and min(exact_margins(model, q)) >= 0:
                floor, point = float(s["loss"]), y.copy()
            return (s["loss"] - initial["loss"]) / loss_scale, conf.gradient(s["gradient"], trans)[free] * scale / loss_scale

        def constraint(t):
            return exact_margins(model, conf.unmap(unpack(t))[0]) * row_scale

        def constraint_jac(t):
            q, trans = conf.unmap(unpack(t))
            return normalized_constraint(model, conf, q, trans, free, donors, [])[1] * scale * row_scale[:, None]

        self.fits += 1
        self.steps[SEED, arm, kind] += 1
        box = [(-start[i] / s, (1 - start[i]) / s) for i, s in zip(free, scale)]
        result = minimize(objective, np.zeros(len(free)), method="SLSQP", jac=True, bounds=box,
                          constraints=[dict(type="ineq", fun=constraint, jac=constraint_jac)],
                          options=dict(maxiter=650, ftol=3e-13))
        candidate = unpack(result.x)
        final_margin = min(exact_margins(model, conf.unmap(candidate)[0]))
        if -1e-7 <= final_margin < 0:
            inside, outside = point.copy(), candidate.copy()
            for _ in range(40):
                mid = .5 * (inside + outside)
                if min(exact_margins(model, conf.unmap(mid)[0])) >= 0:
                    inside = mid
                else:
                    outside = mid
            candidate = inside
        final_p = conf.unmap(candidate)[0]
        if min(exact_margins(model, final_p)) >= 0 and model.score(final_p)["loss"] <= floor + 1e-8:
            point = candidate
        polished, n_polish = refine_observation_block(model, conf, point, fixed, self.deadline)
        if n_polish and min(exact_margins(model, conf.unmap(polished)[0])) >= 0:
            if model.score(conf.unmap(polished)[0])["loss"] <= model.score(conf.unmap(point)[0])["loss"]:
                point = polished
            else:
                n_polish = 0
        row, audit = self.run.accept(point, start, fixed, PARAMETER, VALUE, label, source, "refit",
                                    dict(cpu_seconds=0., wall_seconds=0., calls=calls, iterations=result.nit,
                                         solver_rounds=1, solver_message=str(result.message), observation_polish_steps=n_polish))
        row.update(cpu_seconds=cpu() - start_cpu, wall_seconds=monotonic() - wall)
        self.rows[SEED, arm].append(row)
        write(self.out / "refit_endpoints.tsv", [dict(seed=SEED, arm=arm, phase=kind, **row)], append=True)
        write(self.out / "direction_checks.tsv", [dict(seed=SEED, arm=arm, **r) for r in audit], append=True)
        self.new.append(dict(seed=SEED, arm=arm, phase=kind, attempt=label, optimizer_invocations=1,
                             cpu_seconds=row["cpu_seconds"], evaluations=calls, numerical_outcome=row["outcome"]))
        write(self.out / "refit_budget_ledger.tsv", self.new)
        return True


HardCaseRefits = ReferenceHardCaseRefits

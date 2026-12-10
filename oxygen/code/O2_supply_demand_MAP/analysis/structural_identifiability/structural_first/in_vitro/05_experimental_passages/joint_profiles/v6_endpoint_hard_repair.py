"""Restricted-only repair of the frozen V6 p_mis_base replicate 1488."""
from hashlib import sha256
from time import monotonic

import numpy as np
from scipy.optimize import minimize

from recover_bootstrap_pairs import active_distance, feasible_rows
from scan import (MATERIAL_SEPARATION, STATIONARY, apply_fixed, cpu, exact_margins, fingerprint,
                  independent_score, normalized_constraint, read, stationarity, write)
from v6_pair_array import ArrayRefits


PARAMETER = "p_mis_base"
SEED = 2046120404811488
VALUE = 0.0009912100654216826
SAMPLE_HASH = "18961eca90be409676bf5fe8e2bdf9cb39da255820cdd7135993dc2b4da10be9"
SCHEDULE_HASH = "892507a4b6daf0f7776e8f98a6ab84bde9569b2a3df99ac787fcd212fa3721dc"


def directional_receipt(model, conf, x, index, donors):
    """Check two one-sided differences on the same native transition support."""
    p, transform = conf.unmap(x)
    support = fingerprint(model, p)
    baseline = model.score(p, True)
    analytic = conf.gradient(baseline["gradient"], transform)[index]
    margins, matrix = normalized_constraint(model, conf, p, transform, [index], donors, [])
    last = dict(check="Directional derivative", coordinate=conf.names[index], step="",
                score_error="", margin_error="", passed=False)
    for h in (2e-6, 2e-7, 2e-8):
        for sign in (1., -1.):
            step = sign * h
            if not 0 <= x[index] + step <= 1:
                continue
            values = []
            for delta in (step, step / 2):
                y = x.copy()
                y[index] += delta
                q = conf.unmap(y)[0]
                m = exact_margins(model, q)
                if min(m) < 0 or fingerprint(model, q) != support:
                    break
                values.append((model.score(q)["loss"], m[donors]))
            if len(values) != 2:
                continue
            coarse, fine = values
            gs = (fine[0] - baseline["loss"]) / (step / 2)
            gs_coarse = (coarse[0] - baseline["loss"]) / step
            gm = (fine[1] - margins) / (step / 2)
            gm_coarse = (coarse[1] - margins) / step
            score_scale = max(1., abs(analytic), abs(gs))
            margin_scale = np.maximum(1., np.maximum(abs(matrix[:, 0]), abs(gm)))
            score_error = abs((2 * gs - gs_coarse) - analytic) / score_scale
            margin_error = np.max(abs((2 * gm - gm_coarse) - matrix[:, 0]) / margin_scale)
            passed = bool(score_error <= .005 and margin_error <= .001)
            last.update(step=step, score_error=score_error, margin_error=margin_error, passed=passed)
            if passed:
                return last
    return last


class HardCaseRefits(ArrayRefits):
    """Use the original joint objective, native acceptance and all 110 donor constraints."""

    def __init__(self, anchor, task, original_rows):
        super().__init__(anchor, task["parameter"])
        assert task["parameter"] == PARAMETER and int(task["replicate"]) == 1488
        self.original_rows = {r["attempt"]: r for r in original_rows}
        self.passed = False

    def preflight_gate(self, case):
        assert case.seed == SEED and case.target == PARAMETER and case.value == VALUE
        assert read(self.out / "observations_receipt.tsv")[0]["arrays_sha256"] == SAMPLE_HASH
        controls = [("restricted", "r_reserve_3"), ("unrestricted", "u_reserve_3"),
                    ("unrestricted", "u_reserve_4")]
        rows = []
        for arm, suffix in controls:
            row = self.original_rows[f"{SEED}_{suffix}"]
            x = self.conf.vector(row)
            fixed = self.conf.constraints(*case.fit_target(arm))
            assert np.array_equal(x, apply_fixed(x, fixed))
            p = self.conf.unmap(x)[0]
            independent_score(self.model, p, row)
            diag = stationarity(self.model, self.conf, x, fixed)
            assert abs(diag["norm"] - float(row["stationarity"])) <= max(.0001, .0001 * diag["norm"])
            if arm == "unrestricted":
                assert row["outcome"] == "qualified" and diag["norm"] <= STATIONARY
            margin = exact_margins(self.model, p)
            assert len(margin) == 110 and min(margin) >= 0
            donors = np.argsort(margin)[:4]
            worst = diag["active"][np.argmax(np.abs(diag["residual"]))]
            coordinates = dict.fromkeys((worst, self.conf.idx["shared_count_loading"], self.conf.idx["n_O"]))
            for index in coordinates:
                rows.append(dict(attempt=row["attempt"], **directional_receipt(
                    self.model, self.conf, x, index, donors)))
        event_schedule = "".join(
            f"{self.model.slot_ids[slot]}\t{int(day)}\t{int(prev)}\t{int(gap)}\n"
            for slot, day, prev, gap in zip(self.model.indices, self.model.days,
                                            self.model.previous, self.model.gaps, strict=True))
        primary_time = (self.model.variant == "primary" and self.model.contract == "J" and self.model.cap == 0
                        and len(self.model.indices) == 225 and sha256(event_schedule.encode()).hexdigest() == SCHEDULE_HASH
                        and np.array_equal(self.model.model_ages, [4.] * 4)
                        and np.array_equal(self.model.days[-4:], [4] * 4)
                        and np.array_equal(self.model.gaps[-4:], [0] * 4)
                        and np.array_equal(self.model.previous[-4:], [-1] * 4))
        rows.append(dict(attempt="Frozen event contract", check="225-event schedule, primary A7K ages, strict inheritance",
                         coordinate="", step="", score_error="", margin_error="", passed=primary_time))
        write(self.out / "hard_case_gradient_time_gate.tsv", rows)
        self.passed = all(r["passed"] for r in rows)
        return self.passed

    def candidates(self, case, arm, kind, step):
        assert self.passed and case.seed == SEED and (arm, kind) == ("restricted", "reserve")
        assert step in (4, 5)
        if self.current_start is not None:
            return self.current_start
        fixed = self.conf.constraints(*case.fit_target(arm))
        old = self.conf.vector(self.original_rows[f"{SEED}_r_reserve_3"])
        projected = apply_fixed(self.conf.vector(self.original_rows[f"{SEED}_u_reserve_3"]), fixed)
        # The seed-specific U endpoint supplies a second basin. Check every blend for exact feasibility.
        trials = [("Restricted floor", old)]
        if step == 5:
            trials = [("Projected unrestricted endpoint, blend " + str(w), w * projected + (1 - w) * old)
                      for w in (1., .75, .5, .25, .125)]
            floor = feasible_rows(self.rows[case.seed, arm])[0]
            y = self.conf.vector(floor)
            i = self.conf.idx["class_log_odds"]
            y[i] += .008 if y[i] < .85 else -.008
            trials.append(("Observation-offset perturbation of current restricted floor", y))
        prior = [self.run.start(r) for r in read(self.out / "dispatches.tsv") if r["arm"] == arm]
        for label, start in trials:
            start = apply_fixed(start, fixed)
            if (all(active_distance(self.conf, start, prev, fixed) > MATERIAL_SEPARATION for prev in prior)
                    and min(exact_margins(self.model, self.conf.unmap(start)[0])) >= 0):
                return label, start
        return None

    def optimize(self, case, arm, kind, step):
        """SLSQP on local scaled coordinates, retaining the exact feasible native floor."""
        assert self.passed and case.seed == SEED and (arm, kind) == ("restricted", "reserve")
        assert step in (4, 5)
        label = f"{SEED}_r_reserve_{step + 1}"
        assert not any(r["attempt"] == label for r in self.rows[case.seed, arm])
        started_cpu, wall = cpu(), monotonic()
        source, start = self.candidates(case, arm, kind, step)
        fixed = self.conf.constraints(PARAMETER, VALUE)
        active = np.array([i for i in range(len(start)) if i not in fixed])
        donors = np.arange(110)
        model, conf = self.model, self.conf
        base, transform = conf.unmap(start)
        margins, jac = normalized_constraint(model, conf, base, transform, active, donors, [])
        assert min(margins) >= 0
        initial = model.score(base, True)
        grad = conf.gradient(initial["gradient"], transform)[active]
        # Scale steep columns and near-active rows without changing the constraint set.
        scales = np.clip(1. / np.maximum(1., np.sqrt(np.abs(grad))), .025, .5)
        row_scale = 1. / np.maximum(.05, np.linalg.norm(jac * scales, axis=1))
        scale_j = max(1., np.linalg.norm(grad * scales, ord=np.inf))
        floor, point = float(initial["loss"]), start.copy()
        calls = 0
        def unpack(v):
            x = start.copy()
            x[active] = np.clip(start[active] + scales * v, 0., 1.)
            return x

        def objective(v):
            nonlocal calls, floor, point
            x = unpack(v)
            p, mapping = conf.unmap(x)
            res = model.score(p, True)
            calls += 1
            if res["loss"] < floor and min(exact_margins(model, p)) >= 0:
                floor, point = float(res["loss"]), x.copy()
            return (res["loss"] - initial["loss"]) / scale_j, conf.gradient(res["gradient"], mapping)[active] * scales / scale_j

        def constraint(v):
            return row_scale * exact_margins(model, conf.unmap(unpack(v))[0])

        def constraint_jac(v):
            p, mapping = conf.unmap(unpack(v))
            return row_scale[:, None] * normalized_constraint(model, conf, p, mapping, active, donors, [])[1] * scales

        box = [(-start[i] / d, (1 - start[i]) / d) for i, d in zip(active, scales)]
        self.fits += 1
        self.steps[case.seed, arm, kind] += 1
        res = minimize(objective, np.zeros(len(active)), method="SLSQP", jac=True, bounds=box,
                       constraints=[dict(type="ineq", fun=constraint, jac=constraint_jac)],
                       options=dict(maxiter=650, ftol=3e-13))
        # SLSQP can stop a few ulps outside a donor face. Evaluate a feasible point
        # on the final segment before comparing it with the best feasible iterate.
        candidate = unpack(res.x)
        end_margin = min(exact_margins(model, conf.unmap(candidate)[0]))
        if -1e-7 <= end_margin < 0:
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
        row, audit = self.run.accept(point, start, fixed, PARAMETER, VALUE, label, source, "refit",
                                    dict(cpu_seconds=0, wall_seconds=0, calls=calls, iterations=res.nit,
                                         solver_rounds=1, solver_message=str(res.message), observation_polish_steps=0))
        row.update(cpu_seconds=cpu() - started_cpu, wall_seconds=monotonic() - wall)
        self.rows[case.seed, arm].append(row)
        write(self.out / "refit_endpoints.tsv", [dict(seed=case.seed, arm=arm, phase=kind, **row)], append=True)
        write(self.out / "direction_checks.tsv", [dict(seed=case.seed, arm=arm, **v) for v in audit], append=True)
        self.new.append(dict(seed=case.seed, arm=arm, phase=kind, attempt=label, optimizer_invocations=1,
                             cpu_seconds=row["cpu_seconds"], evaluations=calls, numerical_outcome=row["outcome"]))
        write(self.out / "refit_budget_ledger.tsv", self.new)
        return True

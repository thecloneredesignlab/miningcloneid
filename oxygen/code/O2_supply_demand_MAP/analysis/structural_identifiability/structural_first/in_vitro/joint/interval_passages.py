"""Free-root interval sensitivity of the observed count, death and flow coordinates."""

from collections import Counter, defaultdict
from fractions import Fraction
from flint import arb, arb_mat, ctx
from scipy.linalg import qr
import numpy as np
from interval_operator import exact, operator, MECHANISMS, N, GRID, DT
from records import read

CHROMOSOMES = GRID
M = 14
CAPACITY = 10**12
COMMON_COLS = MECHANISMS + ("eta_H", "eta_M", "class_log_odds", "misseg_dead_share")
MODALITY = {"corrected_count": "C", "death_fraction": "D", "flow": "F"}


def design(case, data):
    assert case == "free"
    graph = read(data / "passages.tsv")
    obs = defaultdict(list)
    for row in read(data / "events.tsv"):
        if row["modality"] in MODALITY:
            obs[row["passage"]].append(row)
    c = {s["event"]: s for rows in obs.values() for s in rows if s["modality"] == "corrected_count"}
    for item in read(data / "flow.tsv"):
        if item["series"] == "linked":
            obs[item["passage"]].append(dict(c[item["event"]], modality="flow"))
    roots = {}
    demand = defaultdict(Counter)
    wanted = defaultdict(set)
    for r in graph:
        node = r["passage_id"]
        parent = r["donor_passage"]
        r["parent"] = parent if r["mixture_rule_free_mixtures"] != "free_simplex" else ""
        roots[node] = roots[r["parent"]] if r["parent"] else node
        r.update(
            root=roots[node], seed=int(float(r["fixed_seed_live_objects"])), dt_last=DT, final=None
        )
        if parent:
            t = round(float(r["donor_model_day"]) * 20)
            r["donor_tick"] = t
            wanted[parent].add(t)
            if "_A7K_" not in node:
                demand[parent][t] += r["seed"]
        for o in obs[node]:
            o["tick"] = round(float(o["model_day"]) * 20)
            wanted[node].add(o["tick"])
    # Include just the portion of the certified design needed for the minor.
    root = "SUM-159_NLS_2N_dp_seed"
    keep = {
        s["passage"]
        for s in read(data / "flow.tsv")
        if s["series"] == "linked" and roots[s["passage"]] == root
    }
    for r in reversed(graph):
        if r["passage_id"] in keep and r["parent"]:
            keep.add(r["parent"])
    return [r for r in graph if r["passage_id"] in keep], obs, demand, wanted


def init_state(row, cols, p, samples, proxies, ones, case):
    seed = exact(Fraction(row["seed"], CAPACITY))
    if row["parent"]:
        x, j = samples[row["parent"]][row["donor_tick"]]
        pi, j = normalize(x, j, ones)
    else:
        pi = arb_mat([[exact(q)] for q in free_profile(row["cohort"])])
        j = arb_mat(N, len(cols))
        for i in range(N - 1):
            j[i, 18 + i], j[N - 1, 18 + i] = arb(1), arb(-1)
    return seed * pi, seed * j, arb(0), arb(0), arb_mat(1, len(cols)), arb_mat(1, len(cols))


def free_profile(cohort):
    center = 46 if cohort == "2N" else 88
    weights = [Fraction(9**4, 9**4 + (n - center) ** 4) for n in CHROMOSOMES]
    return [w / sum(weights) for w in weights]


def rank_context():
    return arb_mat([[1] * N]), arb_mat([[int(i == j) for j in range(N)] for i in range(N)])


def normalize(x, tangent, ones):
    total = (ones * x)[0, 0]
    assert total > 0
    pi = x / total
    return pi, (tangent - pi * (ones * tangent)) / total


def with_params(x, m):
    """Place the mechanistic derivative block at the left of a wider row."""
    return arb_mat([[x[i, j] if j < x.ncols() else 0 for j in range(m)] for i in range(x.nrows())])


def observe(row, x, J, H, V, dH, dV, total, L, p, values, jac):
    label = row["event"]
    kind = MODALITY[row["modality"]]
    if kind == "C":
        c = L + H + V
        assert c * CAPACITY > 1
        values[kind, label] = (c * CAPACITY).mid()
        jac[kind, label] = ((total + dH + dV) / c).entries()
    elif kind == "D":
        eps = exact("1e-12")
        q = p["misseg_dead_share"]
        dead = H + q * V + eps
        live = L + (1 - q) * V + eps
        assert dead > 0 and live > 0, (label, dead, live)
        g = p["class_log_odds"] + (dead / live).log()
        odds = g.exp()
        values[kind, label] = (eps + (1 - 2 * eps) * odds / (1 + odds)).mid()
        dg = (dH + q * dV) / dead - (total + (1 - q) * dV) / live
        dg[0, M + 2] += 1
        dg[0, M + 3] += V / dead + V / live
        jac[kind, label] = dg.entries()
    else:
        pi = x / L
        jp = (J - pi * total) / L
        for i in range(N):
            values[kind, label, i + 22] = pi[i, 0].mid()
            if i < N - 1:
                jac[kind, label, i + 22] = [jp[i, j] for j in range(J.ncols())]


def propagate(
    case, name, wanted_roots=None, design_dir=None, *, parameter_values=None, supply_receipts=None
):
    graph, obs, demand, wanted = design(case, design_dir)
    raw = parameter_values
    p = {key: exact(value) for key, value in raw.items()}
    proxies = {}
    ones, eye = rank_context()
    rates, samples, blocks, checks, predictions = {}, {}, {}, [], {}
    uses = Counter(
        (r["parent"], r["donor_tick"])
        for r in graph
        if r["parent"] and (not wanted_roots or r["root"] in wanted_roots)
    )
    for row in graph:
        node, root, o = row["passage_id"], row["root"], row["oxygen_pct"]
        if wanted_roots and root not in wanted_roots:
            continue
        if root not in blocks:
            local = COMMON_COLS + tuple(f"pi_{n}" for n in CHROMOSOMES[:-1])
            blocks[root] = (local, {})
        cols, jac = blocks[root]
        m = len(cols)
        if o not in rates:
            G, dG, diagonal, Hrate, dHrate, Vrate, dVrate, mask = operator(p, o)
            transport = arb_mat(
                [[diagonal[i] if i == j else 0 for j in range(N)] for i in range(N)]
            )
            rates[o] = G, dG, transport, Hrate, dHrate, Vrate, dVrate, mask
        G, dG, A, BH, dBH, BV, dBV, mask = rates[o]
        x, J, H, V, dH, dV = init_state(row, cols, p, samples, proxies, ones, case)
        if row["parent"]:
            reference = (row["parent"], row["donor_tick"])
            uses[reference] -= 1
            if not uses[reference]:
                del samples[reference[0]][reference[1]]
        assert wanted[node], node
        by_tick = defaultdict(list)
        for r in obs[node]:
            by_tick[r["tick"]].append(r)
        samples[node] = {}
        last = max(wanted[node])
        min_margin = None
        min_density_gap = None
        for t in range(last + 1):
            L = (ones * x)[0, 0]
            assert L > 0 and L < 1, (node, t, L)
            crowd = 1 - L
            if min_density_gap is None or crowd.lower() < min_density_gap:
                min_density_gap = crowd.lower()
            if uses[node, t]:
                samples[node][t] = x, J
            if t in demand[node]:
                margin = L * CAPACITY - demand[node][t]
                if supply_receipts is not None:
                    supply_receipts[node, t] = margin
                assert margin > 0, (case, name, node, t, margin)
                if min_margin is None or margin.lower() < min_margin:
                    min_margin = margin.lower()
            total = ones * J
            for observation in by_tick[t]:
                observe(observation, x, J, H, V, dH, dV, total, L, p, predictions, jac)
            if t == last:
                break
            ratio = (
                exact(row["dt_last"] / DT) if row["final"] is not None and t + 1 == last else arb(1)
            )
            decay = 1 - exact(DT) * ratio * p["k_clear"]
            hyp = (BH * x)[0, 0]
            mis = (BV * x)[0, 0]
            dHyp = (BH * J) + with_params((dBH * x).transpose(), m)
            dMis = (BV * J) + with_params((dBV * x).transpose(), m)
            eh, em = p["eta_H"], p["eta_M"]
            H = decay * H + ratio * eh * hyp
            V = decay * V + ratio * em * crowd * mis
            dH = decay * dH + ratio * eh * dHyp
            dH[0, M] += ratio * hyp
            dV = decay * dV + ratio * em * (crowd * dMis - mis * total)
            dV[0, M + 1] += ratio * crowd * mis
            gx = G * x
            forcing = dG * x
            F = arb_mat(
                [
                    [
                        crowd * forcing[i * M + j, 0] - x[i, 0] * dBH[j, i] if j < M else 0
                        for j in range(m)
                    ]
                    for i in range(N)
                ]
            )
            transport = (1 - ratio) * eye + ratio * (A + crowd * G)
            J = transport * J + ratio * (F - gx * total)
            x = transport * x
        checks.append(
            dict(
                passage=node,
                root=root,
                minimum_supply_margin_cells=str(min_margin) if min_margin is not None else "",
                minimum_logistic_gap=str(min_density_gap),
                operator_mask=mask,
                steps=last,
            )
        )
        if len(checks) % 15 == 0:
            print(f"{case} {name} {ctx.prec} bits: {len(checks)} passages", flush=True)
    return blocks, checks, predictions, raw


def precondition(Mx):
    """Check an approximate dyadic inverse using outward arithmetic."""
    size = Mx.nrows()
    I = arb_mat([[int(i == j) for j in range(size)] for i in range(size)])
    try:
        R = Mx.mid().inv().mid()
        E = I - R * Mx
        norm = max(sum(abs(E[i, j]) for j in range(size)).upper() for i in range(size))
    except (ValueError, ZeroDivisionError):
        return None, arb("inf")
    return R, norm


def qr_take(rows, n, columns=False):
    values = np.array([[float(v.mid()) for v in row] for row in rows])
    if columns:
        values = values.T
    scale = np.max(np.abs(values), axis=0)
    scale[scale == 0] = 1
    values /= scale
    scale = np.max(np.abs(values), axis=1)
    scale[scale == 0] = 1
    values /= scale[:, None]
    return list(map(int, qr(values.T, mode="economic", pivoting=True, check_finite=True)[2][:n]))

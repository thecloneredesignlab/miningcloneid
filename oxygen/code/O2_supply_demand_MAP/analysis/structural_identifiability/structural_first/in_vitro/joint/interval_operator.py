"""Outward-rounded 133-state culture operator and its mechanism derivatives."""

from fractions import Fraction
import hashlib
from flint import arb, arb_mat, fmpq

GRID = tuple(range(22, 155))
N = len(GRID)
DT = Fraction(1, 20)
MECHANISMS = (
    "lam_max",
    "p_mis_base",
    "p_misseg",
    "k_o_mis",
    "p_wgd",
    "buffer_smax",
    "buffer_beta",
    "buffer_n_exp",
    "alpha_o2",
    "gamma_growth",
    "mu_hp",
    "gamma_mu",
    "O2_crit",
    "n_O",
)


def exact(value):
    q = Fraction(str(value))
    return arb(fmpq(q.numerator, q.denominator))


def rates(p, u, O, log=lambda v: v.log()):
    """Production ploidy_related, with independently checked manual gradients."""
    z = p["lam_max"] * 0
    H = p["O2_crit"] ** p["n_O"] / (p["O2_crit"] ** p["n_O"] + O ** p["n_O"])
    HC = p["n_O"] * H * (1 - H) / p["O2_crit"]
    Hn = H * (1 - H) * log(p["O2_crit"] / O)
    ug = u ** p["gamma_growth"]
    um = u ** p["gamma_mu"]
    den = 1 + p["alpha_o2"] * H * ug
    lam = p["lam_max"] / den
    mu = p["mu_hp"] * H * um
    prob = p["p_mis_base"] + p["p_misseg"] * mu / (p["k_o_mis"] + mu)
    v = (1 / u) ** p["buffer_n_exp"]
    logs = log(p["buffer_smax"]) - p["buffer_beta"] * v
    dl = {n: z for n in MECHANISMS}
    dm = dict(dl)
    dp = dict(dl)
    ds = dict(dl)
    dl["lam_max"] = 1 / den
    dl["alpha_o2"] = -p["lam_max"] * H * ug / den**2
    dl["gamma_growth"] = -p["lam_max"] * p["alpha_o2"] * H * ug * log(u) / den**2
    dl["O2_crit"] = -p["lam_max"] * p["alpha_o2"] * ug * HC / den**2
    dl["n_O"] = -p["lam_max"] * p["alpha_o2"] * ug * Hn / den**2
    dm["mu_hp"] = H * um
    dm["gamma_mu"] = mu * log(u)
    dm["O2_crit"] = p["mu_hp"] * um * HC
    dm["n_O"] = p["mu_hp"] * um * Hn
    for n in MECHANISMS:
        dp[n] = p["p_misseg"] * p["k_o_mis"] * dm[n] / (p["k_o_mis"] + mu) ** 2
    dp["p_mis_base"] += 1
    dp["p_misseg"] += mu / (p["k_o_mis"] + mu)
    dp["k_o_mis"] -= p["p_misseg"] * mu / (p["k_o_mis"] + mu) ** 2
    ds["buffer_smax"] = 1 / p["buffer_smax"]
    ds["buffer_beta"] = -v
    ds["buffer_n_exp"] = -p["buffer_beta"] * v * log(1 / u)
    return (lam, mu, prob, logs), [dl, dm, dp, ds]


def encode(value):
    assert value.is_finite()
    m, e = value.mid().man_exp()
    r, re = value.rad().man_exp()
    return dict(mid_man=str(m), mid_exp=str(e), rad_man=str(r), rad_exp=str(re))


def decode(row):
    return arb(
        (int(row["mid_man"]), int(row["mid_exp"])), (int(row["rad_man"]), int(row["rad_exp"]))
    )


def fixed_rates(p, u, oxygen):
    if not oxygen.is_zero():
        return rates(p, u, oxygen)
    # For C,n>0 and O=0, H=1 identically. C and n have zero partials.
    inv_u = 1 / u
    ug, um = u ** p["gamma_growth"], u ** p["gamma_mu"]
    exponent = inv_u ** p["buffer_n_exp"]
    den = 1 + p["alpha_o2"] * ug
    lam = p["lam_max"] / den
    mu = p["mu_hp"] * um
    half = p["k_o_mis"] + mu
    prob = p["p_mis_base"] + p["p_misseg"] * mu / half
    log_survival = p["buffer_smax"].log() - p["buffer_beta"] * exponent
    dl = dict.fromkeys(MECHANISMS, arb(0))
    dm, ds = dl.copy(), dl.copy()
    dl.update(
        lam_max=1 / den,
        alpha_o2=-lam * ug / den,
        gamma_growth=-lam * p["alpha_o2"] * ug * u.log() / den,
    )
    dm.update(mu_hp=um, gamma_mu=mu * u.log())
    dp = {name: p["p_misseg"] * p["k_o_mis"] * dm[name] / half**2 for name in MECHANISMS}
    dp.update(p_mis_base=arb(1), p_misseg=mu / half, k_o_mis=-p["p_misseg"] * mu / half**2)
    ds.update(
        buffer_smax=1 / p["buffer_smax"],
        buffer_beta=-exponent,
        buffer_n_exp=-p["buffer_beta"] * exponent * inv_u.log(),
    )
    return (lam, mu, prob, log_survival), (dl, dm, dp, ds)


class UnresolvedBranch(ValueError):
    pass


def birth_operator(p, O):
    G = arb_mat(N, N)
    dG = [arb_mat(N, N) for j in MECHANISMS]
    mus = []
    dmus = [[] for j in MECHANISMS]
    values = []
    ledger = []
    masks = []
    eps = exact("1e-8")
    w = p["p_wgd"]
    for j, n in enumerate(GRID):
        (lam, mu, prob, logs), grads = fixed_rates(p, arb(n) / 44, O)
        assert prob > 0 and prob < 1 and lam > 0 and mu > 0
        dl, dm, dp, ds = grads
        mus.append(mu)
        for h, name in enumerate(MECHANISMS):
            dmus[h].append(dm[name])
        ordinary = lam * (1 - w)
        whole = lam * w
        dordinary = [dl[name] * (1 - w) - lam * int(name == "p_wgd") for name in MECHANISMS]
        dwhole = [dl[name] * w + lam * int(name == "p_wgd") for name in MECHANISMS]
        pi = (1 - prob) ** n
        kept = []
        S_in = arb(0)
        bio = arb(0)
        prune = arb(0)
        low = arb(0)
        high = arb(0)
        margin = None
        for m in range(n + 1):
            if m:
                pi = pi * (n - m + 1) / m * prob / (1 - prob)
            if pi > eps:
                keep = True
            elif pi < eps:
                keep = False
            else:
                raise UnresolvedBranch(
                    "Probability threshold unresolved: N=" + str(n) + ";m=" + str(m)
                )
            kept.append("1" if keep else "0")
            gap = abs(pi - eps).abs_lower()
            if margin is None or gap < margin:
                margin = gap
            survival = (m * logs).exp() if m else arb(1)
            viable = pi * survival
            bio += 2 * pi * (1 - survival)
            if not keep:
                prune += 2 * viable
                continue
            factor = m / prob - (n - m) / (1 - prob)
            dviable = [viable * (factor * dp[name] + m * ds[name]) for name in MECHANISMS]
            for destination in (n + m, n - m):
                if destination < 22:
                    low += viable
                elif destination > 154:
                    high += viable
                else:
                    i = destination - 22
                    S_in += viable
                    G[i, j] += ordinary * viable
                    for h in range(14):
                        dG[h][i, j] += dordinary[h] * viable + ordinary * dviable[h]
        G[j, j] -= lam
        for h, name in enumerate(MECHANISMS):
            dG[h][j, j] -= dl[name]
        if 2 * n <= 154:
            G[2 * n - 22, j] += whole
            for h in range(14):
                dG[h][2 * n - 22, j] += dwhole[h]
        boundary_wgd = whole if 2 * n > 154 else arb(0)
        b = ordinary * (2 - S_in) + boundary_wgd
        bio *= ordinary
        prune *= ordinary
        low *= ordinary
        high = ordinary * high + boundary_wgd
        account = sum(G[i, j] for i in range(N)) + b - lam * (1 - w)
        assert account.contains(0) and (b - bio - prune - low - high).contains(0)
        ledger.append(
            dict(
                N=n,
                division=lam,
                direct_death=mu,
                buffer=b,
                biological=bio,
                probability_pruning=prune,
                lower_drop=low,
                upper_drop=high,
                account_residual=account,
            )
        )
        values.append(dict(N=n, lam=lam, mu=mu, probability=prob, survival=logs.exp(), buffer=b))
        masks.append(dict(N=n, mask="".join(kept), minimum_margin=margin))
    signature = hashlib.sha256(
        "\n".join(str(r["N"]) + ":" + r["mask"] for r in masks).encode()
    ).hexdigest()
    return dict(
        G=G,
        dG=dG,
        mu=mus,
        dmu=dmus,
        values=values,
        ledger=ledger,
        masks=masks,
        mask_sha256=signature,
    )


def operator(p, oxygen):
    ox = exact(oxygen)
    op = birth_operator(p, ox)
    m = len(MECHANISMS)
    dt = exact(DT)
    mu = op["mu"]
    bio, dbio = [], []
    for n, v, ledger in zip(GRID, op["values"], op["ledger"]):
        (lam, _, prob, logs), (dl, _, dp, ds) = fixed_rates(p, arb(n) / 44, ox)
        s = logs.exp()
        base = 1 - prob * (1 - s)
        f = 1 - base**n
        w = p["p_wgd"]
        rate = 2 * lam * (1 - w) * f
        assert rate > 0 and (rate - ledger["biological"]).contains(
            0
        ), "biological dead stock mismatch"
        bio.append(rate)
        dbio.append(
            [
                2
                * (
                    (dl[k] * (1 - w) - lam * int(k == "p_wgd")) * f
                    - lam * (1 - w) * n * base ** (n - 1) * (-(1 - s) * dp[k] + prob * s * ds[k])
                )
                for k in MECHANISMS
            ]
        )
    diagonal = [1 - dt * mu[j] for j in range(N)]
    assert all(d - dt * v["lam"] > 0 for d, v in zip(diagonal, op["values"])), "clamp branch"
    g = op["G"] * dt
    derivatives = arb_mat(
        [[op["dG"][j][i, k] * dt for k in range(N)] for i in range(N) for j in range(m)]
    )
    return (
        g,
        derivatives,
        diagonal,
        arb_mat([mu]) * dt,
        arb_mat([[x * dt for x in v] for v in op["dmu"]]),
        arb_mat([bio]) * dt,
        arb_mat(dbio).transpose() * dt,
        op["mask_sha256"],
    )

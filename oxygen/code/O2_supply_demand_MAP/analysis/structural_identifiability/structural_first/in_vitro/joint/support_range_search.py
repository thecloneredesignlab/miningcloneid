"""Select V7 range probes from the verified endpoint and fixed-size batch ledgers."""

from support_endpoints import RESOLUTION, TOL


DOMAIN_SIDES = {
    ("p_mis_base", "Lower"), ("p_wgd", "Upper"), ("gamma_growth", "Lower"),
    ("gamma_mu", "Upper"), ("mu_hp", "Upper"),
}
MU_ANCHOR = "b010_3_mu_hp"


def batch_size(point):
    return int(point["processed"]) + int(point["unrun"])


def pick_empty(lo, hi, settings):
    """Try the midpoint, then nearby points inside the requested interval."""
    for fraction in (0.5, 0.625, 0.375, 0.75, 0.25, 0.875, 0.125):
        x = lo + fraction * (hi - lo)
        if all(abs(x - y) > TOL for y in settings):
            return x
    return None


def independent_probe(point):
    total = batch_size(point)
    if int(point["verified"]) == 0:
        return None
    if total == 199:
        return 399
    if total == 399 and (float(point["p_upper"]) < .05 or float(point["p_lower"]) > .05):
        return 799
    return None


def plan_side(side, points):
    """Return the next coordinate, planned denominator, prior anchor and reason."""
    name, direction = side["parameter"], side["side"]
    if side["status"] != "Unresolved":
        return None, side["reason"]
    records = [p for p in points if p["parameter"] == name]
    if (name, direction) == ("mu_hp", "Upper"):
        initial = next(p for p in records if p["anchor"] == MU_ANCHOR)
        if (initial["processed"], initial["unrun"]) == ("25", "174"):
            return (float(initial["coordinate"]), 199, MU_ANCHOR, "Continue frozen 25-of-199 batch"), ""
    if side["excluded_coordinate"] == "":
        if (name, direction) not in DOMAIN_SIDES:
            raise ValueError(f"Unregistered missing-bracket direction: {name} {direction}")
        face = 0.0 if direction == "Lower" else 1.0
        at_face = next((p for p in records if abs(float(p["coordinate"]) - face) <= TOL), None)
        if at_face is None or batch_size(at_face) == 199:
            return (face, 399, at_face["anchor"] if at_face else "", "Independent domain-edge review"), ""
        if at_face["decision"] == "Inconclusive" and independent_probe(at_face) == 799:
            return (face, 799, at_face["anchor"], "Independent domain-edge Monte Carlo review"), ""
        return None, "Domain-edge evidence remains unresolved after the registered precision review"

    lo, hi = sorted(float(side[f"{field}_coordinate"]) for field in ("excluded", "retained"))
    interior = [p for p in records if lo + TOL < float(p["coordinate"]) < hi - TOL]
    tested = [float(p["coordinate"]) for p in records]
    undecided = [p for p in interior if p["decision"] not in {"Excluded", "Retained"}]
    if len(undecided) < 3:
        # Within this window either decisive outcome satisfies the width target.
        left, right = max(lo, hi - RESOLUTION), min(hi, lo + RESOLUTION)
        if left >= right:
            left, right = lo, hi
        coordinate = pick_empty(left, right, tested)
        if coordinate is not None:
            return (coordinate, 199, "", "New interior bracket probe"), ""

    # Use existing observations and an independent seed block if interior probes
    # are already inconclusive. Do not pool batches or retest a settled point.
    precision = [(p, independent_probe(p)) for p in undecided]
    precision = [(p, total) for p, total in precision if total]
    if precision:
        p, total = min(precision, key=lambda item: (
            max(float(item[0]["coordinate"]) - lo, hi - float(item[0]["coordinate"])),
            item[1], -abs(int(item[0]["exceedances"]) / int(item[0]["verified"]) - .05),
        ))
        return (float(p["coordinate"]), total, p["anchor"], "Independent interior precision review"), ""
    return None, "The bracket remains wider than target after the registered flank and precision reviews"

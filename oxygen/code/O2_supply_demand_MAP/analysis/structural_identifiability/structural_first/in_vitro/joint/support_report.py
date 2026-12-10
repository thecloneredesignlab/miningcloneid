"""Render the V1-to-four-readout report from frozen TSV evidence and its endpoint ledger."""

import argparse
from base64 import b64encode
from collections import Counter
from fractions import Fraction
from html import escape
from math import log1p
from pathlib import Path
from subprocess import check_output
from urllib.parse import quote
from xml.etree import ElementTree as ET

from native_prediction_ranges import AT_BOUND, PREDICTION, TO_BOUND
from records import read, write
from support_bootstrap import load_vector, open_culture
from support_endpoints import RESOLUTION, TOL, inventory


SECTIONS = (
    ("question", "Research question"),
    ("observations", "Four-readout design"),
    ("structure", "Structural certificates"),
    ("fit", "Joint fit and profiles"),
    ("support", "Calibrated support"),
    ("interpretation", "Experimental interpretation"),
    ("appendix", "Additional flow samples"),
    ("evidence", "Verification and evidence"),
)

STYLE = """
:root{--ink:#192d42;--muted:#4d6075;--line:#d8e1eb;--paper:#f6f8fa;--teal:#176c61;--blue:#24547f;--amber:#9b5a1e;--red:#9e4029}
*,*::before,*::after{box-sizing:border-box}
body{margin:0;background:var(--paper);color:var(--ink);font:16px/1.58 'Helvetica Neue',Arial,sans-serif}
a{color:var(--blue);text-underline-offset:.16em} :focus-visible{outline:2px solid var(--blue);outline-offset:3px}
header{background:#162d45;color:#f3f7fb;padding:.7rem 2rem;font-size:.85rem;border-bottom:3px solid #7da2c5}
.layout{width:min(1440px,100% - 3rem);margin:auto;display:grid;grid-template-columns:205px minmax(0,1fr);gap:clamp(1rem,3.2vw,3rem)}
aside{position:sticky;top:1rem;align-self:start;margin-top:2rem;border-right:1px solid var(--line);padding-right:.75rem}
nav ul{list-style:none;padding:0} nav a{display:block;text-decoration:none;padding:.46rem .55rem;border-left:3px solid transparent;color:var(--muted);font-size:.87rem}
nav a:hover{color:var(--blue);background:#edf2f6}
nav h2{font-size:.76rem;text-transform:uppercase;letter-spacing:.08em;color:var(--muted);margin:.3rem .55rem}
section{padding:2.25rem 0;border-bottom:1px solid var(--line);scroll-margin-top:1rem}
section:last-child{min-height:75vh;border:0}
h1,h2,h3,p,figure{margin-top:0}
h1,main h2{font-family:Georgia,serif;font-weight:500;letter-spacing:-.035em;line-height:1.08}
h1{font-size:clamp(2.35rem,5vw,4.45rem);max-width:23ch;margin-bottom:1rem}
main h2{font-size:clamp(1.8rem,3.5vw,3rem);margin-bottom:1rem}
h3{font-size:1.08rem;margin:1.35rem 0 .5rem}p{max-width:83ch;margin-bottom:.82rem}
.lead{font-size:1.15rem;color:#354f69}
.small,.links{font-size:.86rem;color:var(--muted)}
.callout{padding:.8rem 1rem;background:#e8f0f7;border-left:4px solid #587fa8}
.wrap{overflow:auto;border:1px solid var(--line);border-radius:.25rem;background:white;margin:.85rem 0}
table{border-collapse:collapse;text-align:left;width:100%;font-size:.86rem;font-variant-numeric:tabular-nums}
table.wide{min-width:38rem}td,th{padding:.54rem .64rem;vertical-align:top;border-bottom:1px solid #e3eaf0}
thead th{background:#e7eff7;color:#254361}
tbody tr:nth-child(even){background:#f6f9fc}code{background:#edf2f7;border-radius:.2rem;padding:.05rem .22rem;overflow-wrap:anywhere}
figure{margin:.9rem 0;border:1px solid var(--line);background:#fff;border-radius:.3rem}
figcaption{padding:.72rem .85rem;background:#fff;color:var(--muted);font-size:.86rem;border-bottom:1px solid var(--line)}
figcaption strong{display:block;color:var(--ink);margin-bottom:.2rem}
.plot{overflow:auto;padding:.4rem}.plot svg{display:block;width:100%;height:auto;min-width:760px}
.plot .support-plot{min-width:980px}
.support-figure,.support-endpoints{container-type:inline-size}
.support-scroll-cue,.endpoint-column-label{display:none}
@container (max-width:993px){
.support-scroll-cue{display:block;margin:0;padding:.45rem .85rem;font-size:.82rem;color:var(--muted);background:#f3f7fb}
}
@container (max-width:570px){
.support-endpoints table.wide,.support-endpoints tbody{display:block;min-width:0}
.support-endpoints thead{position:absolute;width:1px;height:1px;overflow:hidden;clip-path:inset(50%);white-space:nowrap}
.support-endpoints tbody tr{display:grid;padding:.65rem;gap:.35rem;border-bottom:1px solid var(--line)}
.support-endpoints tbody tr:last-child{border-bottom:0}
.support-endpoints th,.support-endpoints td{display:block;padding:0;border:0;overflow-wrap:anywhere}
.support-endpoints tbody th{color:var(--ink)}
.endpoint-column-label{display:block;color:var(--muted);font-size:.78rem;font-weight:650}
}
.cards{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:.55rem;padding:.7rem}
.card{border:1px solid var(--line);border-radius:.25rem;min-width:0}
.card h4{margin:.5rem .75rem 0}.card svg{width:100%;height:auto;display:block}
svg text{font-family:Arial,sans-serif;fill:#3e566c}
summary{cursor:pointer;color:var(--blue);font-weight:650}details{border:1px solid var(--line);padding:.65rem;background:#fff;margin:.75rem 0}
@media(max-width:850px){.layout{width:calc(100% - 1rem);grid-template-columns:118px minmax(0,1fr);gap:.65rem}aside{padding-right:.25rem}nav a{font-size:.76rem;padding:.35rem}.cards{grid-template-columns:1fr}header{padding:.6rem}}
@media print{body{background:#fff}.layout{display:block;width:100%}aside{display:none}.plot svg,.plot .support-plot,table.wide{min-width:0}.support-scroll-cue{display:none}.card{break-inside:avoid}}
"""


def esc(s):
    return escape(str(s), quote=True)


def fmt(x, digits=6):
    return f"{float(x):.{digits}g}" if x not in (None, "") else "—"


def code(s):
    return f"<code>{esc(s)}</code>"


def href(path, label):
    return f'<a href="{quote(str(path), safe="/#_.-")}">{esc(label)}</a>'


def rel(path, root):
    return path.resolve().relative_to(root.resolve()).as_posix()


def links(*parts):
    return '<p class="links">' + " · ".join(parts) + "</p>"


def table(label, headers, rows, wide=False, responsive=False):
    role = lambda value: f' role="{value}"' if responsive else ""
    thead = "".join(f'<th scope="col"{role("columnheader")}>{esc(s)}</th>' for s in headers)
    labels = [f'<span class="endpoint-column-label" aria-hidden="true">{esc(h)}</span>' for h in headers] if responsive else None
    body = "".join(
        f'<tr{role("row")}><th scope="row"{role("rowheader")}>{r[0]}</th>'
        + "".join(
            f'<td{role("cell")}>{labels[i] if labels else ""}{value}</td>' for i, value in enumerate(r[1:], 1)
        )
        + "</tr>"
        for r in rows
    )
    wrap_class = "wrap support-endpoints" if responsive else "wrap"
    return (
        f'<div class="{wrap_class}" role="region" tabindex="0" aria-label="{esc(label)}">'
        f'<table class="{"wide" if wide else ""}"{role("table")}>'
        f'<thead{role("rowgroup")}><tr{role("row")}>{thead}</tr></thead>'
        f'<tbody{role("rowgroup")}>{body}</tbody></table></div>'
    )


def sect(key, heading, body):
    return f'<section id="{key}"><h2>{esc(heading)}</h2>{body}</section>'


def primary_calendar(source, root):
    namespace = "http://www.w3.org/2000/svg"
    ET.register_namespace("", namespace)
    svg = ET.parse(root / "invitro_joint_flow_observation_sources.svg").getroot()
    primary = {r["sample"] for r in read(source / "inputs/flow.tsv") if r["series"] == "linked"}
    previous = None
    for node in list(svg):
        sample = node.get("data-flow")
        if sample and sample not in primary:
            svg.remove(node)
        elif node.text == "Flow, additional (4)":
            assert previous is not None and previous.tag == "{" + namespace + "}polygon"
            svg.remove(previous)
            svg.remove(node)
        elif (node.text or "").startswith("Flow dates assume"):
            node.text = "Flow dates assume sampling at the last recorded harvest, before transfer."
        previous = node
    assert {node.get("data-flow") for node in svg if node.get("data-flow")} == primary
    return ET.tostring(svg, encoding="unicode")


def svg_chart(name, rows):
    ymax = max(1.0, max(float(p["rise"]) for p in rows if p["rise"]))
    x = lambda z: 42 + 305 * float(z)
    y = lambda z: 147 - 133 * log1p(max(0, float(z))) / log1p(ymax * 1.05)
    out = [f'<path d="M42 12V147H347" fill="none" stroke="#93a6b9"/>']
    previous_y = 1e6
    for real in (0, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 3000):
        yy = y(real)
        if real > ymax or previous_y - yy < 18:
            continue
        previous_y = yy
        out.append(
            f'<path d="M42 {yy:.2f}H347" stroke="#dce5ed"/><text x="36" y="{yy+4:.2f}" text-anchor="end" font-size="11">{real:g}</text>'
        )
    prev = None
    for r in sorted(rows, key=lambda r: float(r["normalized"])):
        here = x(r["normalized"])
        if r["status"] == "supply excluded":
            out.append(f'<text x="{here:.2f}" y="163" text-anchor="middle" font-size="11">×</text>')
            prev = None
            continue
        if not r["rise"]:
            prev = None
            continue
        yy = y(r["rise"])
        valid = r["status"] == "verified"
        if prev and valid:
            out.append(
                f'<path d="M{prev[0]:.2f} {prev[1]:.2f}L{here:.2f} {yy:.2f}" stroke="#176c61" stroke-width="1.6" fill="none"/>'
            )
        if float(r["value"]) == 0 and name in ("p_misseg", "buffer_beta"):
            pts = f"{here:.2f},{yy-5:.2f} {here+5:.2f},{yy:.2f} {here:.2f},{yy+5:.2f} {here-5:.2f},{yy:.2f}"
            mark = f'<polygon points="{pts}" fill="#a75229"/>'
        else:
            mark = f'<circle cx="{here:.2f}" cy="{yy:.2f}" r="3.1" fill="{"#176c61" if valid else "white"}" stroke="#176c61"/>'
        out.append(
            f'<g><title>Fixed {fmt(r["value"])}, rise {fmt(r["rise"])}, {esc(r["status"])}</title>{mark}</g>'
        )
        prev = (here, yy) if valid else None
    out.extend(
        f'<text x="{x(t)}" y="177" text-anchor="middle" font-size="11">{t:g}</text>'
        for t in (0, 0.5, 1)
    )
    return (
        f'<div class="card"><h4>{code(name)}</h4><svg viewBox="0 0 370 185" role="img"'
        f' aria-label="{esc(name)} four-readout profile">{"".join(out)}</svg></div>'
    )


def interval_figure(sides, points, witnesses):
    x = lambda z: 176 + 520 * float(z)
    out = []
    for tick in (0, 0.2, 0.4, 0.6, 0.8, 1):
        at = x(tick)
        out.append(
            f'<path d="M{at} 28V600" stroke="#dbe4eb"/><text x="{at}" y="621" text-anchor="middle" font-size="12">{tick:g}</text>'
        )
    for i in range(0, len(sides), 2):
        lower, upper = sides[i : i + 2]
        name = lower["parameter"]
        y = 36 + 40 * (i // 2)
        low, high = x(lower["retained_coordinate"]), x(upper["retained_coordinate"])
        center = x(lower["estimate_coordinate"])
        out.append(f'<text x="15" y="{y+6}" font-size="13">{esc(name)}</text>')
        out.append(f'<path d="M{low} {y}H{high}" stroke="#176c61" stroke-width="5"/>')
        out.append(f'<path d="M{center-5} {y}l5 -5 5 5 -5 5Z" fill="#182e45"/>')
        for rr in (lower, upper):
            end = x(rr["retained_coordinate"])
            direction = -1 if rr["side"] == "Lower" else 1
            if rr["excluded_coordinate"] != "":
                far = x(rr["excluded_coordinate"])
                out.append(f'<path d="M{end} {y+4}H{far}" stroke="#bf792b" stroke-width="3"/>')
            if rr["status"] == "Unresolved":
                out.append(
                    f'<path d="M{end+direction*4} {y-4}l{direction*5} 4 {-direction*5} 4" fill="none" stroke="#a45d1c"/>'
                )
            if "domain boundary" in rr["status"]:
                out.append(f'<path d="M{end} {y-6}v12" stroke="#38506a"/>')
        for p in points:
            if p["parameter"] != name:
                continue
            z = x(p["coordinate"])
            yy = y + 10
            decision = p["decision"]
            if decision == "Excluded":
                shape = f'<path d="M{z-3} {yy-3}l6 6m0 -6l-6 6" stroke="#a6442b"/>'
            else:
                shape = f'<circle cx="{z}" cy="{yy}" r="3" fill="{"#176c61" if decision=="Retained" else "white"}" stroke="#176c61"/>'
            out.append(f'<g><title>{esc(decision)} at {fmt(p["fixed_value"])}</title>{shape}</g>')
        for i, loc in enumerate(witnesses[name]):
            z = x(loc)
            yy = y - (9 if i == 0 else 16)
            shape = (
                f'<circle cx="{z}" cy="{yy}" r="3" fill="#3465a0"/>'
                if not i
                else f'<rect x="{z-3}" y="{yy-3}" width="6" height="6" fill="#72508c"/>'
            )
            out.append(shape)
    out.append(
        '<text x="436" y="643" text-anchor="middle" font-size="12">Position in registered parameter domain</text>'
    )
    return f'<svg viewBox="0 0 726 653" role="img" aria-label="Four-readout support directions and structural witnesses for all 14 mechanisms">{"".join(out)}</svg>'


STATISTICAL = "Statistical endpoint bracket"
FITTED_BOUND = "Fitted domain boundary"
SUPPORTED_BOUND = "Supported to domain boundary"
ENDPOINT_TYPES = (STATISTICAL, FITTED_BOUND, SUPPORTED_BOUND)


def sealed_support(run, mechanism_names):
    """Read the sealed publication without deriving fresh decisions from fitted vectors."""
    source = run / "run_receipt.tsv"
    if not source.exists():
        return None
    receipt, = read(source)
    if receipt["status"] != "Complete" or int(receipt["unresolved_directions"]):
        return None
    if int(receipt["order_conflicts"]) or receipt.get("adjudication_required", "False") != "False":
        raise ValueError("Sealed V7 support contains pending adjudication")
    evidence = read(run / "direction_evidence.tsv")
    summary = read(run / "range_table.tsv")
    names = list(mechanism_names)
    keys = [(name, side) for name in names for side in ("Lower", "Upper")]
    evidence_by_side = {(r["parameter"], r["side"]): r for r in evidence}
    if (len(names) != 14 or len(evidence) != 28 or set(evidence_by_side) != set(keys)
            or [r["parameter"] for r in summary] != names
            or (int(receipt["parameters"]), int(receipt["directions"])) != (14, 28)):
        raise ValueError("The sealed publication must enumerate 14 mechanisms and both directions for each")
    committed = {(r["parameter"], r["side"]): r for r in read(run / "endpoint_status.tsv")}
    ordered = [evidence_by_side[key] for key in keys]
    for r in summary:
        for side in ("Lower", "Upper"):
            key = (r["parameter"], side)
            endpoint = evidence_by_side[key]
            prefix = side.lower() + "_"
            if (endpoint["status"] not in ENDPOINT_TYPES or endpoint["status"] != endpoint["range_disposition"]
                    or endpoint["later_retained"] or r["estimate"] != endpoint["estimate"]
                    or any(endpoint[field] != r[prefix + field] for field in (
                        "domain", "retained", "excluded", "width", "status", "reason", "later_retained", "supply_excluded"
                    )) or any(endpoint[field] != committed[key][field] for field in (
                        "estimate_coordinate", "retained_coordinate", "excluded_coordinate", "status"
                    ))):
                raise ValueError(f"The sealed endpoint tables disagree for {key}")
            center = float(endpoint["estimate_coordinate"])
            inside = float(endpoint["retained_coordinate"])
            lower = side == "Lower"
            edge = 0 if lower else 1
            if not -TOL <= center <= 1 + TOL or not -TOL <= inside <= 1 + TOL:
                raise ValueError(f"The sealed coordinate is outside its registered domain for {key}")
            if endpoint["status"] == STATISTICAL:
                outside = float(endpoint["excluded_coordinate"])
                valid = -TOL <= outside < inside <= center + TOL if lower else center - TOL <= inside < outside <= 1 + TOL
                if (not valid or abs(abs(inside - outside) - float(endpoint["width"])) > TOL
                        or float(endpoint["width"]) > RESOLUTION + TOL):
                    raise ValueError(f"The sealed statistical bracket does not meet width and ordering rules for {key}")
            elif (abs(inside - edge) > TOL or endpoint["excluded_coordinate"] or endpoint["width"]
                  or (endpoint["status"] == FITTED_BOUND and abs(center - edge) > TOL)
                  or (endpoint["status"] == SUPPORTED_BOUND and abs(center - edge) <= TOL)):
                raise ValueError(f"The sealed domain status does not match its coordinates for {key}")
    points = read(run / "tested_values.tsv")
    tested = {r["anchor"]: r for r in points}
    terminal = read(run / "anchor_results.tsv")
    if (not terminal or len(tested) != len(points) or any(r != tested.get(r["anchor"]) for r in terminal)
            or sum(int(r["processed"]) for r in terminal) != int(receipt["processed_pairs"])
            or sum(int(r["verified"]) for r in terminal) != int(receipt["verified_pairs"])
            or sum(int(r["processed"]) + int(r["unrun"]) for r in terminal) != int(receipt["scheduled_pairs"])):
        raise ValueError("The final anchor evidence does not match its signed-off accounting")
    return ordered, points, terminal


def endpoint_label(row):
    if row["status"] == STATISTICAL:
        return (f'R {fmt(row["retained"], 8)} / E {fmt(row["excluded"], 8)}',
                f'Normalized width {float(row["width"]):.5f}')
    label = "Fit at domain" if row["status"] == FITTED_BOUND else "Retained at domain"
    return f'{label} {fmt(row["domain"], 8)}', ""


def sealed_interval_figure(sides):
    x = lambda coord: 367 + 450 * min(1, max(0, float(coord)))
    last = 58 + 43 * 13
    out = [
        '<title id="sealed-support-title">Conditional four-readout support for all 14 mechanism parameters</title>',
        '<desc id="sealed-support-desc">Each row shows the joint estimate, the retained extents of its sampled component,'
        ' and lower and upper endpoint types with native parameter values. A separate amber track connects'
        ' the retained and excluded measurements at statistical brackets. The table below repeats the results.</desc>',
        '<text x="16" y="23" font-size="14" font-weight="bold">Mechanism</text>',
        '<text x="138" y="23" font-size="14" font-weight="bold">Lower endpoint · native values</text>',
        '<text x="592" y="23" text-anchor="middle" font-size="14" font-weight="bold">Registered domain</text>',
        '<text x="841" y="23" font-size="14" font-weight="bold">Upper endpoint · native values</text>',
    ]
    for i, (lower, upper) in enumerate(zip(sides[::2], sides[1::2])):
        y = 58 + 43 * i
        if i % 2 == 0:
            out.append(f'<rect x="10" y="{y-19}" width="1080" height="43" rx="3" fill="#f3f7fb"/>')
    for tick in (0, .25, .5, .75, 1):
        at = x(tick)
        out.append(f'<path d="M{at} 39V{last+24}" stroke="#d5e1e9"/>'
                   f'<text x="{at}" y="{last+43}" text-anchor="middle" font-size="13">{tick:g}</text>')
    for i, (lower, upper) in enumerate(zip(sides[::2], sides[1::2])):
        y = 58 + 43 * i
        name = lower["parameter"]
        center = x(lower["estimate_coordinate"])
        low, high = x(lower["retained_coordinate"]), x(upper["retained_coordinate"])
        out.append(f'<g><title>{esc(name)}. Joint estimate {fmt(lower["estimate"], 8)}</title>'
                   f'<text x="16" y="{y+5}" font-size="14" font-weight="bold">{esc(name)}</text>'
                   f'<path d="M{low} {y}H{high}" fill="none" stroke="#176c61" stroke-width="4" stroke-linecap="round"/>'
                   f'<path d="M{center-6} {y}l6 -6 6 6 -6 6Z" fill="#172c41" stroke="white" stroke-width="1"/>')
        for left, row in enumerate((lower, upper)):
            near = x(row["retained_coordinate"])
            column = 138 if left == 0 else 841
            text, sub = endpoint_label(row)
            out.append(f'<g><title>{esc(row["side"])}. {esc(row["status"])}. {esc(text)}. {esc(sub)}</title>'
                       f'<text x="{column}" y="{y+(0 if sub else 5)}" font-size="13">{esc(text)}</text>')
            if row["status"] == STATISTICAL:
                far = x(row["excluded_coordinate"])
                yy = y + 12
                out.append(f'<text x="{column}" y="{y+15}" font-size="11.5">{esc(sub)}</text>'
                           f'<path d="M{near} {yy}H{far}" stroke="#a85f22" stroke-width="2.1"/>'
                           f'<path d="M{near} {yy-4}v8" stroke="#176c61" stroke-width="2.2"/>'
                           f'<path d="M{far-3.5} {yy-3.5}l7 7m0 -7l-7 7" stroke="#9e4029" stroke-width="1.8"/>')
            elif row["status"] == FITTED_BOUND:
                out.append(f'<path d="M{near-5} {y-13}h10m-5 0v6" stroke="#172c41" stroke-width="2" fill="none"/>')
            else:
                out.append(f'<rect x="{near-3.5}" y="{y-16}" width="7" height="7" fill="white" stroke="#176c61" stroke-width="2"/>')
            out.append('</g>')
        out.append('</g>')
    out.append(f'<text x="592" y="{last+65}" text-anchor="middle" font-size="13">Normalized position in each registered domain</text>')
    return (f'<svg xmlns="http://www.w3.org/2000/svg" class="support-plot" viewBox="0 0 1100 {last+76}"'
            f' role="img" aria-labelledby="sealed-support-title sealed-support-desc">{"".join(out)}</svg>')


def sealed_side_text(row):
    label, sub = endpoint_label(row)
    return esc(row["status"]) + "<br>" + esc(label) + (f"<br>{esc(sub)}" if sub else "")



def side_text(row):
    text = esc(row["status"])
    if row["excluded"] != "":
        mode = "Bracket" if row["status"] == "Statistical endpoint bracket" else "Coarse span"
        a, b = sorted((float(row["retained"]), float(row["excluded"])))
        text += f"<br>{mode} {fmt(a)}–{fmt(b)}"
    else:
        text += f'<br>Nearest retained extent {fmt(row["retained"])}'
    if row["supply_excluded"] != "":
        text += f'<br>Supply exclusion at {fmt(row["supply_excluded"])}'
    if row["later_retained"]:
        text += f'<br>Later retained {esc(row["later_retained"])}'
    return text


def seed144_comparison(folder, root, primary):
    receipt, = read(folder / "scan/scan_receipt.tsv")
    directions = read(folder / "direction_comparison.tsv")
    by_side = {(r["parameter"], r["side"]): r for r in directions}
    expected = {(name, side) for name, kind, side in primary if kind == "joint"}
    if receipt["status"] != "Complete" or len(directions) != 28 or set(by_side) != expected:
        raise ValueError("Expected a complete seed144 comparison for the 28 V7 directions")
    for (name, side), r in by_side.items():
        baseline = primary[name, "joint", side]
        for field in ("inside", "outside"):
            paired = r["v7_" + field]
            saved = baseline[field + "_value"]
            if bool(paired) != bool(saved) or (paired and float(paired) != float(saved)):
                raise ValueError(f"The V7 comparison endpoint does not match the archive for {name} {side}")

    def rank(r, prefix, group="rank"):
        first, last = (r[f"{prefix}_{group}_{end}"] for end in ("best", "worst"))
        if not first or first == last:
            return first
        return f"{first}–{last}"

    def endpoint(r, prefix):
        limit = r[prefix + "_limit"]
        if r[prefix + "_readout"]:
            limit = r[prefix + "_readout"].capitalize() + " · " + r[prefix + "_sample"]
        pct = float(r[prefix + "_inside_pct"])
        delta = f"{pct:+,.2f}%" if pct else "0%"
        order = rank(r, prefix)
        order_text = f"<br>Rank {esc(order)}" if order else ""
        return (
            f'<strong>{fmt(r[prefix + "_inside"])}</strong> ({esc(delta)})<br>'
            f'<span class="small">{esc(limit)}{order_text}</span>'
        )

    def bracket(r, prefix, kind):
        start, stop = (r[f"{prefix}_{kind}{end}"] for end in ("inside", "outside"))
        if not stop:
            return "—"
        result = f"{fmt(start)} → {fmt(stop)}"
        if kind == "supply_":
            result += " · " + esc(r[prefix + "_supply_constraint"])
        return result

    rows = []
    details = []
    for name in dict.fromkeys(r["parameter"] for r in directions):
        lower, upper = (by_side[name, side] for side in ("Lower", "Upper"))
        rows.append((f'<span style="white-space:nowrap">{code(name)}</span>',
                     fmt(lower["v7_center"]), endpoint(lower, "v7"), endpoint(upper, "v7"),
                     fmt(lower["seed144_center"]), endpoint(lower, "seed144"), endpoint(upper, "seed144")))
        for r in (lower, upper):
            common = [rank(r, prefix, "common_rank") for prefix in ("v7", "seed144")]
            details.append((
                code(name), esc(r["side"]), esc(r["comparison"]),
                " / ".join(map(esc, common)) if all(common) else "—",
                bracket(r, "v7", ""), bracket(r, "seed144", ""),
                bracket(r, "v7", "supply_"), bracket(r, "seed144", "supply_"),
            ))

    def first_limits(prefix):
        return Counter(r[prefix + "_readout"] or "domain" for r in directions
                       if r[prefix + "_readout"] or "domain boundary" in r[prefix + "_limit"].lower())

    v7, seed = first_limits("v7"), first_limits("seed144")
    comparisons = Counter(r["comparison"] for r in directions)
    comparable = sum(r["v7_outside_pct"] != "" and r["seed144_outside_pct"] != ""
                     and r["v7_readout"] != "" and r["seed144_readout"] != "" for r in directions)
    supply_after = sum(bool(r["seed144_supply_outside"]) and bool(r["seed144_readout"])
                       and abs(float(r["seed144_outside"]) - float(r["seed144_center"]))
                       < abs(float(r["seed144_supply_inside"]) - float(r["seed144_center"]))
                       for r in directions)
    pdf_file = folder / "paired_tolerance_ranges.pdf"
    preview = (folder / "paired_tolerance_ranges_preview.png").read_bytes()
    if not pdf_file.is_file() or not preview.startswith(b"\x89PNG\r\n\x1a\n"):
        raise ValueError("Expected the paired-range PDF and its PNG preview")
    figure = b64encode(preview).decode("ascii")
    return (
        '<div id="reference-point-comparison">'
        '<h3>Sensitivity to the choice of reference point</h3>'
        '<p>The four-readout joint optimum is the primary reference. The comparison uses the original 14 '
        'production seed144 mechanism values with the same V7 observation parameters, empirical founder '
        'mixtures, strict donor inheritance, passage schedule, and 16 linked flow samples. Prediction changes '
        'are measured relative to the predictions at each reference using the primary tolerances above.</p>'
        '<figure><figcaption><strong>Prediction tolerance ranges at two reference points</strong>'
        'Each row uses one shared axis in the parameter’s original units and its own display scale. '
        'Blue diamonds mark the V7 joint optimum and orange circles mark production seed144. '
        'Bars connect the verified passing endpoints. Labels at the left and right ends show the first limit '
        'in each direction. Count and Flow label the readout that first crosses tolerance. '
        'At bound means the reference starts at the domain boundary. To bound means the tested range passes '
        'up to that boundary. Vertical caps mark domain boundaries. '
        'The scope is one-parameter prediction tolerance with the other parameters fixed.</figcaption>'
        '<div class="plot" tabindex="0" aria-label="Scrollable paired prediction tolerance ranges">'
        f'<img src="data:image/png;base64,{figure}" style="display:block;width:100%;height:auto;min-width:690px" '
        'alt="For each of 14 mechanisms, a blue V7 range and diamond above an orange seed144 range and circle. '
        'Labels at both ends identify the first limit. The following table gives the passing endpoints, '
        'reference values, and limits."></div></figure>'
        + links(href(rel(pdf_file, root), "Download the labeled comparison (PDF)"))
        + '<p class="small">Each cell shows the last passing value and signed change from its own reference, '
        'followed by the first limit and the rank when a prediction crossing was observed. Smaller absolute '
        'changes rank higher. Ranks are calculated separately for increases and decreases at each reference '
        'and displayed as ranges when crossing brackets overlap. A zero at a starting domain boundary '
        'indicates no room to scan in that direction. A domain boundary reached within tolerance retains the '
        'tested change up to that boundary.</p>'
        + table("One-parameter ranges and side-specific ranks at the V7 and seed144 references",
                ("Mechanism", "V7 estimate", "V7 lower", "V7 upper", "Seed144 estimate", "Seed144 lower",
                 "Seed144 upper"), rows, True)
        + f'<p>Counts limit {v7["count"]} directions first at V7 and {seed["count"]} at seed144. '
        f'Flow increases from {v7["flow"]} to {seed["flow"]} and domain limits fall from {v7["domain"]} '
        f'to {seed["domain"]}. Of the {comparable} directions with a prediction crossing at both references, '
        f'{comparisons["Seed144 more sensitive"]} cross after a smaller change at seed144, '
        f'{comparisons["V7 more sensitive"]} after a smaller change at V7, and '
        f'{comparisons["Crossing brackets overlap"]} have overlapping brackets. Decreasing '
        '<code>buffer_smax</code> ranks first at both references, with the first limiting readout changing '
        'from counts to flow. At seed144, the three smallest upward crossing brackets '
        '(<code>buffer_n_exp</code>, <code>lam_max</code>, and <code>p_misseg</code>) overlap. '
        'Decreasing <code>p_wgd</code> stays within tolerance to its lower domain bound '
        'at V7 and reaches flow tolerance before the bound at seed144. '
        f'All {supply_after} observed seed144 supply deficits occur beyond an observed prediction crossing.</p>'
        '<details><summary>All 28 directional comparisons and crossing brackets</summary>'
        '<p class="small">Common ranks use only directions with prediction crossings at both references, '
        'listed as V7 / seed144. Prediction brackets run from the last passing to the first failing value. '
        'Supply brackets run from the last feasible to the first infeasible value, using the native '
        'donor-constraint labels. Dashes indicate an unavailable bracket or rank.</p>'
        + table("Directional comparisons and prediction or donor-supply brackets",
                ("Mechanism", "Side", "Crossing comparison", "Common ranks", "V7 prediction bracket",
                 "Seed144 prediction bracket", "V7 supply bracket", "Seed144 supply bracket"), details, True)
        + "</details>"
        + links(*(href(rel(folder / file, root), label) for file, label in (
            ("direction_comparison.tsv", "Full directional comparison"),
            ("direction_rankings.tsv", "Directional ranks"),
            ("preflight/validation.tsv", "Seed144 preflight"),
            ("scan/endpoint_replay.tsv", "Endpoint replays"),
            ("REPORT.md", "Seed144 comparison methods"),
        )))
        + "</div>"
    )


def native_comparison_rows(folder, primary):
    """Cross-check the paired archive against the V7 ranges and seed144 replay evidence."""
    paired = read(folder / "parameter_ranges.tsv")
    directions = read(folder / "directional_ranges.tsv")
    by_side = {(r["environment"], r["parameter"], r["side"]): r for r in directions}
    v7_keys = {(name, side) for name, kind, side in primary if kind == "joint"}
    expected = {(arm, name, side) for arm in ("v7", "seed144") for name, side in v7_keys}
    if (len(v7_keys) != 28 or len(directions) != 56 or set(by_side) != expected
            or len(paired) != 14 or {r["parameter"] for r in paired} != {name for name, _ in v7_keys}):
        raise ValueError("Expected 14 parameters and 56 native comparison directions")
    for row in paired:
        name = row["parameter"]
        for arm in ("v7", "seed144"):
            for side in ("Lower", "Upper"):
                direction = by_side[arm, name, side]
                for field in ("inside", "outside", "percent_change", "limit", "readouts"):
                    if row[f"{arm}_{side.lower()}_{field}"] != direction[field]:
                        raise ValueError(f"Paired value mismatch for {arm} {name} {side} {field}")
                if row[f"{arm}_center"] != direction["center"]:
                    raise ValueError(f"Paired reference mismatch for {arm} {name} {side}")
    for name, side in v7_keys:
        saved, row = primary[name, "joint", side], by_side["v7", name, side]
        expected_reason = TO_BOUND if row["limit"] == AT_BOUND else row["limit"]
        if (float(row["inside"]) != float(saved["inside_value"])
                or row["outside"] != saved["outside_value"] or row["readouts"] != saved["limiting_readout"]
                or row["trigger_samples"] != saved["sample"] or expected_reason != saved["reason"]):
            raise ValueError(f"Native comparison does not reproduce the V7 direction for {name} {side}")

    refined = read(folder / "refined_endpoints.tsv")
    replays = read(folder / "endpoint_replay_audit.tsv")
    replay_by_id = {r["point_id"]: r for r in replays}
    probes = {r["point_id"]: r for r in read(folder / "production/endpoint_replay/scores.tsv")}
    if (len(refined) != 21 or len(replays) != 42 or len(replay_by_id) != 42
            or len({(r["parameter"], r["side"]) for r in refined}) != 21):
        raise ValueError("Expected 21 refined seed144 directions and 42 independent replays")
    replay_ids = set()
    for verified in refined:
        name, side = verified["parameter"], verified["side"]
        row = by_side["seed144", name, side]
        if (any(row[k] != verified[k] for k in row) or verified["both_endpoints_replayed"] != "True"
                or row["limit"] != PREDICTION or not 0 < float(row["bracket_width"]) <= 0.001):
            raise ValueError(f"Refined bracket mismatch for seed144 {name} {side}")
        readouts = ("growth", "karyotype", "flow")
        thresholds = {kind: float(verified[kind + "_tolerance"]) for kind in readouts}
        for end in ("inside", "outside"):
            point = row[end + "_point"]
            replay_ids.add(point)
            audit, replay = replay_by_id[point], probes[point]
            if (audit["passed"] != "True" or audit["days_or_supply_reproduced"] != "True"
                    or replay["status"] != "Verified" or replay["parameter"] != name
                    or float(replay["value"]) != float(row[end])):
                raise ValueError(f"Independent replay mismatch for {name} {side} at {point}")
            exceeded = [kind for kind in readouts if float(verified[f"{kind}_{end}_change"]) > thresholds[kind]]
            if ",".join(exceeded) != (row["readouts"] if end == "outside" else ""):
                raise ValueError(f"Readout crossing mismatch for {name} {side} at {point}")
    if replay_ids != set(replay_by_id) or replay_ids != set(probes):
        raise ValueError("Unexpected point in the independent replay ledger")
    return paired, by_side


def pdf_preview(pdf, page=1, dpi=130):
    preview = check_output(["pdftoppm", "-f", str(page), "-l", str(page), "-r", str(dpi),
                            "-png", "-singlefile", str(pdf)])
    if not preview.startswith(b"\x89PNG\r\n\x1a\n"):
        raise ValueError(f"Expected a PNG preview of {pdf.name} page {page}")
    return b64encode(preview).decode("ascii")


def sensitivity_scale_figures(folder, root):
    editions = (
        ("prediction_tolerance_log10.pdf", "Log10 axis",
         "Ticks show raw parameter values. Both pages use the same log10 window for each parameter."),
        ("prediction_tolerance_unit_interval.pdf", "0–1 axis",
         "Positions use linear rescaling over the full registered V7 domain. The seed144 page marks the two "
         "native lower bounds that differ from V7."),
    )
    available = [bool((folder / filename).is_file()) for filename, _, _ in editions]
    if not any(available):
        return ""
    if not all(available):
        raise ValueError("Expected both two-page sensitivity PDFs")
    downloads = []
    panels = []
    for filename, label, explanation in editions:
        pdf = folder / filename
        downloads.append(href(rel(pdf, root), f"Download {label} PDF (2 pages)"))
        pages = []
        for page, arm in enumerate(("V7 four-readout analysis", "Seed144 native production"), 1):
            preview = pdf_preview(pdf, page=page, dpi=105)
            pages.append(
                f'<figure><figcaption><strong>{esc(arm)}</strong></figcaption>'
                f'<div class="plot" tabindex="0" aria-label="{esc(arm)} ranges">'
                f'<img loading="lazy" src="data:image/png;base64,{preview}" '
                'style="display:block;width:100%;height:auto;min-width:740px" '
                f'alt="{esc(arm)}. Fourteen passing ranges, references, and directional limits on the {esc(label)}.">'
                '</div></figure>'
            )
        panels.append(f'<details><summary>{esc(label)} previews</summary><p>{esc(explanation)}</p>'
                      + "".join(pages) + '</details>')
    return (
        '<div id="native-sensitivity-scales"><h4>Separate views on two horizontal scales</h4>'
        '<p>Each PDF shows V7 on page 1 and seed144 native production on page 2. Both scales use the paired '
        'table’s passing endpoints, reference values, and limit labels. Values printed at the right of each '
        'plot are in the original parameter units.</p>'
        + links(*downloads) + "".join(panels) + "</div>"
    )


def native_range_comparison(folder, root, primary):
    paired, by_side = native_comparison_rows(folder, primary)
    pdf = folder / "native_prediction_tolerance_ranges_refined.pdf"
    figure = pdf_preview(pdf)

    def endpoint(row):
        limit = row["limit"]
        day_switch = bool(row["observation_day_switches"] or row["propagation_day_switches"])
        if limit == PREDICTION:
            readouts = row["readouts"].split(",")
            label = " + ".join(name.capitalize() for name in readouts)
            if len(readouts) > 1:
                label += " · Order unresolved"
        else:
            label = {AT_BOUND: "At bound", TO_BOUND: "To bound"}[limit]
        if day_switch:
            label += " †"
        percentage = float(row["percent_change"])
        delta = f"{percentage:+,.2f}%" if percentage else "0%"
        return (f'<strong>{fmt(row["inside"], 8)}</strong> ({esc(delta)})<br>'
                f'<span class="small">{esc(label)}</span>')

    rows = []
    for r in paired:
        name = r["parameter"]
        cells = [code(name)]
        for arm in ("v7", "seed144"):
            cells.extend((fmt(r[f"{arm}_center"], 8),
                          *(endpoint(by_side[arm, name, side]) for side in ("Lower", "Upper"))))
        rows.append(cells)
    counts = {
        arm: Counter(r["readouts"] if r["limit"] == PREDICTION else r["limit"]
                     for (environment, _, _), r in by_side.items() if arm == environment)
        for arm in ("v7", "seed144")
    }
    v7, seed = counts["v7"], counts["seed144"]
    evidence = (
        ("parameter_ranges.tsv", "14-parameter ranges"),
        ("directional_ranges.tsv", "56 directional records"),
        ("refined_endpoints.tsv", "21 refined brackets and readout changes"),
        ("refined_bracket_day_switches.tsv", "Day transitions"),
        ("endpoint_replay_audit.tsv", "42 independent endpoint replays"),
        ("seed144_growth_tolerance_checks.tsv", "Half and double growth tolerances"),
        ("REPORT.md", "Methods and verification"),
    )
    return (
        '<div id="native-seed144-comparison">'
        '<h3>Comparison with the native seed144 production analysis</h3>'
        '<p>The V7 four-readout joint optimum is the primary reference, with strict donor inheritance, '
        'a fixed observation calendar and 16 linked flow samples. The native seed144 comparison uses '
        'the original production reference and its own rules for selecting observation and propagation days, '
        'with growth, karyotype and 20 flow samples. Seed144 applies a growth tolerance of log(1.05) per day '
        'and 0.05 total variation to each karyotype and flow distribution. V7 uses the four tolerances above. '
        'The reference vector, observation contract and day-selection rules differ together.</p>'
        '<figure><figcaption><strong>Prediction-tolerance ranges in the two native environments</strong>'
        'The upper blue range is V7 and the lower orange range is seed144. Each row uses a shared axis in the '
        'parameter’s original units. The markers show the reference values. † marks a day switch within the '
        'bracket. A plus sign joins readouts that exceeded tolerance at the same failing probe.</figcaption>'
        '<div class="plot" tabindex="0" aria-label="Scrollable prediction-tolerance ranges for both native environments">'
        f'<img src="data:image/png;base64,{figure}" style="display:block;width:100%;height:auto;min-width:690px" '
        'alt="Fourteen paired prediction-tolerance ranges with reference markers and directional limits. '
        'The next table lists all values and annotations."></div></figure>'
        + links(href(rel(pdf, root), "Download the refined comparison (PDF)"))
        + '<p class="small">Each endpoint is the last passing sampled value before the first failure. '
        'Percentages are relative to the reference in that environment. At bound means the reference starts '
        'at the domain boundary. To bound means predictions stay within tolerance through the tested boundary. '
        'The 21 refined seed144 brackets each have an independently replayed passing and failing probe.</p>'
        + table("Fourteen mechanism parameters in the native V7 and seed144 environments",
                ("Mechanism", "V7 optimum", "V7 lower", "V7 upper", "Seed144 reference", "Seed144 lower",
                 "Seed144 upper"), rows, True)
        + sensitivity_scale_figures(folder, root)
        + '<p><strong>Findings shared across environments.</strong> Flow limits both sides of <code>buffer_n_exp</code>. '
        'Both sides of <code>p_misseg</code> and the lower side of <code>buffer_smax</code> have narrow ranges '
        'relative to their references. The relative range of <code>buffer_beta</code> is similar in the two '
        'environments, with flow first in seed144 and count first in V7. The lower sides of <code>alpha_o2</code>, '
        '<code>mu_hp</code> and <code>gamma_mu</code> start at the domain boundary in both environments.</p>'
        + '<p><strong>Findings that depend on the analysis conditions.</strong> '
        + f'In seed144, flow limits {seed["flow"]} directions first, karyotype limits {seed["karyotype"]}, '
        f'and {seed[AT_BOUND] + seed[TO_BOUND]} stop at domain bounds. In V7, count limits {v7["count"]} first, '
        f'flow limits {v7["flow"]}, and {v7[AT_BOUND] + v7[TO_BOUND]} stop at domain bounds. '
        'The upper side of <code>p_wgd</code> and <code>gamma_growth</code> allows a larger relative change '
        'in V7. Both sides of <code>n_O</code> allow larger changes in seed144. '
        'In seed144, the order of the karyotype and flow crossings remains unresolved on the lower side '
        'of <code>k_o_mis</code>. Flow is the only readout above tolerance on the failing end of each † bracket. '
        'The sequence of the day switch and prediction crossing within each bracket remains unresolved.</p>'
        + '<p class="small">These ranges describe prediction changes with the other parameters fixed. '
        'The calibrated support section addresses what the joint fit can accommodate after the other active '
        'parameters refit.</p>'
        + links(*(href(rel(folder / file, root), label) for file, label in evidence))
        + '</div>'
    )


def within_environment_comparison(folder, root):
    gate, = read(folder / "refit_gate.tsv")
    scan, = read(folder / "scan_verified.tsv")
    if gate["status"] != "Passed" or scan["status"] != "Passed":
        raise ValueError("Expected the independently verified native refit and sensitivity scan")
    figures = []
    for name, label in (("v7", "V7 conditions"), ("native", "Seed144 native production conditions")):
        pdf = folder / f"prediction_tolerance_within_{name}.pdf"
        rows = read(folder / f"{name}_within_environment_ranges.tsv")
        keys = {(r["parameter"], r["side"], r["reference"]) for r in rows}
        expected = {(p, side, ref) for p, _, _ in keys for side in ("Lower", "Upper")
                    for ref in ("refit", "seed144")}
        if len(rows) != 56 or len(keys) != 56 or keys != expected:
            raise ValueError(f"Expected 14 mechanisms and two reference lanes under {label}")
        previews = []
        for page, scale in enumerate(("Raw values on a log10 axis", "Common 0–1 axis"), 1):
            preview = pdf_preview(pdf, page=page, dpi=100)
            previews.append(
                f'<figure><figcaption><strong>{esc(scale)}</strong></figcaption>'
                f'<div class="plot" tabindex="0" aria-label="{esc(label)}">'
                f'<img loading="lazy" src="data:image/png;base64,{preview}" '
                'style="display:block;width:100%;height:auto;min-width:740px" '
                'alt="Fourteen mechanism rows with a blue refit above an orange seed144 range. '
                'Reference values, endpoints, and limit labels use their respective colors."></div></figure>'
            )
        figures.append(f'<details><summary>{esc(label)}</summary>' + "".join(previews) + "</details>")
    return (
        '<div id="within-environment-sensitivity"><h3>Two parameter references within each environment</h3>'
        '<p>Blue shows the refit for the environment on the page. Orange shows the 14 original seed144 '
        'mechanism values run in that same environment. The observation and passage rules, founder '
        'specification and nuisance parameters are shared by the two lanes on each page. Each scan measures '
        'prediction changes from its own reference while changing one mechanism at a time.</p>'
        '<p>V7 uses the four-readout joint fit. The native production comparison uses a 14-mechanism refit '
        'with the six estimated nuisance parameters held at the original production values. '
        f'The independently replayed native objective is {fmt(gate["refit_q"], 11)} for the refit '
        f'and {fmt(gate["original_q"], 11)} for the original fit. The two pages in each PDF show the same '
        'ranges on log10 and common 0–1 axes. All printed endpoint values are in the original units.</p>'
        + links(*(href(rel(folder / file, root), label) for file, label in (
            ("prediction_tolerance_within_v7.pdf", "V7 comparison PDF"),
            ("prediction_tolerance_within_native.pdf", "Native production comparison PDF"),
            ("v7_within_environment_ranges.tsv", "V7 endpoint table"),
            ("native_within_environment_ranges.tsv", "Native production endpoint table"),
            ("REPORT.md", "Refit and replay verification"),
        )))
        + "".join(figures) + "</div>"
    )


def sensitivity_section(folder, root, comparison=None, native=None, within=None):
    receipt, = read(folder / "run_receipt.tsv")
    endpoints = read(folder / "ranges.tsv")
    names = list(dict.fromkeys(r["parameter"] for r in endpoints))
    primary = {(r["parameter"], r["readout"], r["side"]): r for r in endpoints
               if float(r["tolerance_factor"]) == 1}

    def limitation(r):
        outside = f' at {fmt(r["outside_value"])}' if r["outside_value"] else ""
        details = f' · {r["limiting_readout"]}, {r["sample"]}' if r["limiting_readout"] else ""
        return esc(r["reason"] + outside + details)

    joint_rows = []
    readout_rows = []
    for name in names:
        lo, hi = (primary[name, "joint", direction] for direction in ("Lower", "Upper"))
        joint_rows.append((code(name), fmt(lo["inside_value"]), fmt(hi["inside_value"]),
                           limitation(lo), limitation(hi)))
        for kind in ("count", "death", "karyotype", "flow"):
            lo, hi = (primary[name, kind, direction] for direction in ("Lower", "Upper"))
            readout_rows.append((code(name), esc(kind.capitalize()), fmt(lo["inside_value"]),
                                 fmt(hi["inside_value"]), limitation(lo), limitation(hi)))

    matched = [
        (code(r["parameter"]) + " = " + fmt(r["value"]), esc(r["mode"]), esc(r["status"]),
         *(f'{100 * float(r[k]):.5g} ({esc(r[k + "_sample"])})' if r[k] else "—"
           for k in ("count", "death", "karyotype", "flow")))
        for r in read(folder / "matched_comparison.tsv")
    ]

    def figure(filename, title, caption):
        xml = (folder / filename).read_text(encoding="utf-8")
        return (f'<figure><figcaption><strong>{esc(title)}</strong>{esc(caption)}</figcaption>'
                f'<div class="plot" tabindex="0">{xml}</div></figure>')

    evidence = [("ranges.tsv", "All tolerances and boundaries"), ("point_summary.tsv", "Per-point maxima"),
                ("sample_changes.tsv.gz", "Sample-level changes (TSV.gz)"), ("sample_index.tsv", "Sample key"),
                ("matched_comparison.tsv", "Matched probes"), ("validation.tsv", "Validation checks"),
                ("run_receipt.tsv", "Run receipt")]
    refinement = ""
    if (folder / "refinement_before_after.tsv").is_file():
        compare = read(folder / "refinement_before_after.tsv")
        switched = sum(r["previous_reason"] == "Infeasible donor supply"
                       and r["refined_reason"] == "Prediction tolerance exceeded"
                       and bool(r["supply_outside"]) for r in compare)
        refined_rows = [
            (code(r["parameter"]), esc(r["side"]), fmt(r["previous_inside"]), esc(r["previous_reason"]),
             fmt(r["refined_inside"]), fmt(r["refined_outside"]),
             esc(" · ".join(s for s in (r["refined_reason"], r["refined_readout"], r["refined_sample"]) if s)),
             fmt(r["refined_gap"]))
            for r in compare
        ]
        refinement = (
            f'<p class="callout">The refinement added {esc(receipt["new_points"])} probes. '
            f"In {switched} of the six directions previously limited by donor supply, a feasible probe crossed a "
            "prediction tolerance before the separate supply boundary. Eight directions already reached their "
            "parameter-domain boundary. The comparison table preserves the original and refined brackets.</p>"
            + f'<details><summary>Before and after for all 28 directions</summary>{table("Refinement comparison", ("Parameter", "Side", "Original inside", "Original limit", "Refined inside", "Refined outside", "Refined limit", "Normalized gap"), refined_rows, True)}</details>'
        )
        evidence.extend([("refinement_before_after.tsv", "Before and after for all 28 directions"),
                         ("new_probes.tsv", "New refinement probes"),
                         ("endpoint_replay.tsv", "Independent endpoint replay"),
                         ("refinement_budget.tsv", "Evaluation accounting")])
    reference_comparison = seed144_comparison(comparison, root, primary) if comparison is not None else ""
    if native is not None and reference_comparison:
        reference_comparison = (
            '<details id="within-v7-reference-comparison"><summary>Reference-point comparison within V7</summary>'
            + reference_comparison + '</details>'
        )
    native_comparison = native_range_comparison(native, root, primary) if native is not None else ""
    if within is not None and native_comparison:
        native_comparison = (
            '<details><summary>Earlier comparison across the two environments</summary>'
            + native_comparison + "</details>"
        )
    return sect(
        "prediction-sensitivity",
        "One-parameter prediction sensitivity",
        """<p>Each sweep starts from the four-readout best fit and changes a single mechanism. The other mechanisms, observation parameters, founder mixtures, passage calendar, donor-inheritance rule, and 16 measured flow profiles stay fixed. Downstream compositions can change through propagation. The bootstrap support analysis above refits the other active parameters at each tested value.</p>
<p>Changes are evaluated at the recorded observation times. The primary tolerances are 5% relative for corrected visible-object counts, 2 percentage points for the death-classification probability conditional on the count residual, and 0.05 total variation for each complete karyotype or flow distribution. Total variation is half the summed absolute difference in bin probabilities. These tolerances specify prediction changes of interest.</p>"""
        + f'<p class="small">{esc(receipt["evaluated_points"])} sampled parameter values across {esc(receipt["parameters"])} mechanisms. The limits below mark verified points in the sampled range connected to the reference. Donor infeasibility and numerical failures interrupt that range. The downloadable table includes half and double tolerances.</p>'
        + refinement
        + figure("prediction_sensitivity_ranges.svg", "Where all four predictions stay within tolerance",
                 "The diamond marks the fitted reference. Teal shows the sampled range around it. "
                 "The common plotting scale is the registered parameter coordinate, with native endpoints on the right.")
        + table("Prediction tolerance ranges by mechanism",
                ("Parameter", "Lower sampled value", "Upper sampled value", "Lower limit", "Upper limit"),
                joint_rows, True)
        + f'<details><summary>Ranges by individual readout</summary>{table("Readout-specific ranges", ("Parameter", "Readout", "Lower sampled value", "Upper sampled value", "Lower limit", "Upper limit"), readout_rows, True)}</details>'
        + figure("prediction_sensitivity_curves.svg", "Prediction change by readout",
                 "The horizontal dashed line marks the primary tolerance. The vertical dotted line marks the fitted "
                 "reference. Ticks along the lower edge mark unavailable evaluations. Horizontal labels are native parameter values.")
        + "<h3>Matched probes with fixed and refitted parameters</h3><p>Both rows at a given value use the same baseline predictions for comparison. Each cell reports the largest sampled change and the sample where it occurs.</p>"
        + table("Maximum prediction changes at matched bootstrap probes",
                ("Fixed value", "Treatment of other parameters", "Status", "Count (%)", "Death (pp)",
                 "Karyotype (TV × 100)", "Flow (TV × 100)"), matched, True)
        + links(*(href(rel(folder / file, root), label) for file, label in evidence))
        + (within_environment_comparison(within, root) if within is not None else "")
        + native_comparison
        + reference_comparison,
    )


def sealed_support_section(sides, points, terminal, artifact):
    counts = Counter(row["status"] for row in sides)
    pairs = [p for p in points if int(p.get("processed") or 0)]
    denominators = [int(p["processed"]) + int(p["unrun"]) for p in pairs]
    rows = [[code(low["parameter"]), fmt(low["estimate"], 9), sealed_side_text(low), sealed_side_text(up)]
            for low, up in zip(sides[::2], sides[1::2])]
    detail = [
        [code(p["parameter"]) + " = " + fmt(p["fixed_value"], 9),
         fmt(p["observed_rise"]), f'{int(p["processed"]) + int(p["unrun"]):,}',
         " / ".join(f"{int(p[key]):,}" for key in ("verified", "unresolved", "unrun")),
         f'{float(p["p_lower"]):.6f}–{float(p["p_upper"]):.6f}',
         f'{float(p["mc_lower"]):.6f}–{float(p["mc_upper"]):.6f}', esc(p["decision"])]
        for p in pairs
    ]
    final_primary = next((r for r in terminal if r["anchor"] == "p_mis_base_lower_final_primary"
                          and r["decision"] == "Retained"), None)
    final_note = (
        f'<p>The last calibration retained <code>{esc(final_primary["parameter"])}</code> at '
        f'{fmt(final_primary["fixed_value"], 9)} with {int(final_primary["verified"]):,} verified pairs of '
        f'{int(final_primary["processed"])+int(final_primary["unrun"]):,} registered. Its conservative lower Monte Carlo '
        f'limit was {float(final_primary["mc_lower"]):.6f}. The previously excluded flank and this retained point closed '
        'the final bracket.</p>'
        if final_primary is not None else ""
    )
    return sect(
        "support",
        "Calibrated support under the four-readout fit",
        """<p>At each fixed parameter value, the restricted fit generates the longitudinal count and death observations and the chromosome counts. The 16 measured flow densities stay fixed in the restricted and unrestricted refits. Each pair uses the same simulated observations in both arms. All four readouts enter both scores, and the refits preserve the recorded donor links and root proxies.</p>"""
        + f'<p>The registered number of pairs B varied by fixed value. The sealed ledger has {len(pairs)} calibrated fixed values with B from {min(denominators):,} to {max(denominators):,}. Accepted pairs pass independent score and nesting checks. The lower tail bound uses the verified exceedances. The upper bound also treats every unresolved or unrun pair as an exceedance. Both use the full registered denominator and a plus-one correction.</p>'
        + """<p>A point is excluded when the upper tail bound and its exact-binomial 95% Monte Carlo limit are both below 0.05. It is retained when the lower tail bound and limit are both above 0.05. All other decisions are inconclusive. A statistical endpoint bracket requires an ordered retained and excluded pair separated by at most 0.02 of the registered parameter domain. These are pointwise decisions for the sampled component adjacent to the joint estimate.</p>"""
        + f'<p class="callout"><strong>All 28 directions are characterized.</strong> {counts[STATISTICAL]} have statistical endpoint brackets, {counts[FITTED_BOUND]} are fitted domain boundaries, and {counts[SUPPORTED_BOUND]} are supported to the domain boundary. The endpoint table gives the native values and the width in normalized coordinates.</p>'
        + '<figure class="support-figure"><figcaption id="sealed-support-caption"><strong>Four-readout support for all 14 mechanisms</strong> The teal line spans the retained extents of the sampled component containing the joint estimate (dark diamond). The amber track joins the green retained tick (R) to the rust exclusion cross (E). A dark cap marks a fitted domain boundary. An outlined green square marks support to the domain boundary.</figcaption>'
        + '<p class="support-scroll-cue" id="support-scroll-cue">Scroll the plot sideways. The table below lists every endpoint.</p>'
        + f'<div class="plot" role="region" tabindex="0" aria-label="Four-readout support plot" aria-describedby="sealed-support-caption">{sealed_interval_figure(sides)}</div></figure>'
        + table("All 28 endpoint directions", ("Mechanism", "Joint estimate", "Lower endpoint", "Upper endpoint"),
                rows, wide=True, responsive=True)
        + final_note
        + '<details><summary>Pointwise calibration, pair counts, and Monte Carlo bounds</summary>'
        + table("Anchor decisions", ("Fixed value", "Observed rise", "B", "Verified / unresolved / unrun",
                                     "Tail bounds", "95% MC envelope", "Decision"), detail, True)
        + '</details>'
        + links(artifact("range_table.tsv", "14-parameter range table"),
                artifact("direction_evidence.tsv", "28 endpoint directions and evidence"),
                artifact("tested_values.tsv", "Calibrated fixed-value ledger"),
                artifact("anchor_results.tsv", "Final calibration"),
                artifact("run_receipt.tsv", "Sealed run receipt")),
    )



def render(source, run, output, *, evidence_root=None, sensitivity=None, published_support=False,
           seed144=None, native=None, within=None, context_support=None):
    if any(path is not None for path in (seed144, native, within)) and sensitivity is None:
        raise ValueError("The sensitivity comparisons require the primary V7 sensitivity results")
    root = output.parent if evidence_root is None else evidence_root
    src = lambda path, label: href(rel(source / path, root), label)
    artifact = lambda path, label: href(rel(run / path, root), label)
    context_artifact = (lambda path, label: href(rel(context_support / path, root), label)) if context_support else artifact
    sealed = None
    if published_support:
        model = open_culture(source)
        center = load_vector(model, source / "F16_w1/baseline/best.tsv")
        sealed = sealed_support(run, model.par.names[:14])
        sides = sealed[0] if sealed else read(run / "endpoint_status.tsv")
        grid = read(source / "F16_w1/profile_summary.tsv")
    else:
        model, center, sides, grid = inventory(source, run)
    points = sealed[1] if sealed else read(run / "tested_values.tsv") if (run / "tested_values.tsv").exists() else []
    if not sealed:
        witness_values = []
        for w in ("original", "second"):
            params = {
                r["parameter"]: float(Fraction(r["value"]))
                for r in read(source / "structural_inputs" / (w + ".tsv"))
            }
            p, _ = model.par.unpack(center)
            coordinate_values = [
                params.get(name, p[i]) for name, i in zip(model.par.names, model.par.slots)
            ]
            witness_values.append(model.par.normal(coordinate_values))
        witness = {
            name: [float(w[model.par.indices[name]]) for w in witness_values]
            for name in model.par.names[:14]
        }
    intervals = []
    for lower, upper in zip(sides[::2], sides[1::2]):
        assert lower["parameter"] == upper["parameter"]
        row = dict(parameter=lower["parameter"], estimate=lower["estimate"])
        for prefix, s in (("lower", lower), ("upper", upper)):
            row.update(
                {
                    prefix + "_" + k: s[k]
                    for k in (
                        "status",
                        "domain",
                        "retained",
                        "excluded",
                        "width",
                        "supply_excluded",
                        "later_retained",
                        "reason",
                    )
                }
            )
        intervals.append(row)
    if not published_support:
        write(run / "interval_summary.tsv", intervals)

    calendar = primary_calendar(source, root)
    flow_register = read(source / "inputs/flow.tsv")
    if not published_support:
        write(run / "primary_flow_samples.tsv", [r for r in flow_register if r["series"] == "linked"])
        write(
            run / "primary_readout_coverage.tsv",
            [r for r in read(source / "harvest_coverage.tsv") if r["flow_samples"] == "16"],
        )
    sections = [
        """<section id="question"><h1>What four longitudinal readouts identify in culture</h1>
<p class="lead">V1 asked how the starting mixture assigned to each culture passage affects what can be learned from counts. This report asks whether the same mechanisms can still be hidden when the model also has to explain measured death, chromosome counts, and flow cytometry.</p>
<p>V1 used 335 recorded counts across 114 passages. The same records supplied 114 fitted passage slopes and 221 post-seeding count outcomes conditional on the seed records. When passage-start mixtures were free, changes in those mixtures could compensate for mechanism changes locally. Restoring recorded donor links made the count analysis informative under stronger initial-state assumptions.</p>
<p>The joint observation map distinguishes all 14 mechanisms locally at two feasible structural witnesses under the registered flow mapping. The fitted profiles and conditional calibration assess how the finite observations restrict individual values under strict donor inheritance.</p>"""
        + ('<p class="callout">The completed four-readout calibration characterizes both directions for every mechanism under strict donor inheritance. The results below distinguish statistical brackets from limits set by the registered parameter domain.</p>' if sealed else "")
        + table(
            "V1 and the four-readout joint design",
            ("Question", "V1 count-based study", "Four-readout joint study"),
            [
                [
                    "Observed information",
                    "Passage slopes and count trajectories derived from the same counts",
                    "Longitudinal counts and death fractions, full karyotype histograms, and flow density coordinates",
                ],
                [
                    "Free starting mixtures",
                    "Starting mixtures could compensate locally for mechanism changes",
                    "All 14 mechanism directions are locally distinguishable at both tested feasible points",
                ],
                [
                    "Strict donor inheritance",
                    "The direct C1 count Jacobian had rank 16 of 16 at 18 tested points, including 14 mechanisms and two visibility parameters",
                    "The joint profiles and support analysis condition on the recorded donor graph and root proxies",
                ],
            ],
            True,
        )
        + links(href("invitro_passage_structural_identifiability_v1.html", "V1 source report"))
        + "</section>"
    ]
    sections.append(
        sect(
            "observations",
            "The four assays in the actual passage calendar",
            """<p>The joint fit uses 225 corrected visible-object counts, 195 death-classification fractions, six chromosome-count specimens with 104 scored cells, and 16 processed G0/G1 flow profiles. Counts and death retain their original denominators. Each cytometry profile contributes one density contrast on a 200-bin ploidy grid.</p>
<p class="callout">The 16 flow profiles are assigned to the final recorded harvest of their passage, before transfer. Each assigned harvest is referenced by a later seeding record. Physical aliquot timing, gating, and DNA calibration remain experimental conditions.</p>"""
            f'<figure><figcaption><strong>Passage calendar and measurement sources</strong>Diamonds show the 16 flow profiles in the joint analysis.</figcaption><div class="plot" tabindex="0">{calendar}</div></figure>'
            + links(
                src("inputs/flow.tsv", "Sample and harvest assignments") if sealed and not context_support else
                context_artifact("primary_flow_samples.tsv", "Sample and harvest assignments"),
                src("harvest_coverage.tsv", "Observation coverage") if sealed and not context_support else
                context_artifact("primary_readout_coverage.tsv", "Observation coverage"),
            ),
        )
    )

    cert = []
    rank_summary = [
        r for r in read(source / "structural_comparison.tsv") if r["readouts"] == "CDKF16"
    ]
    if not published_support:
        write(run / "joint_structural_results.tsv", rank_summary)
    for w in ("original", "second"):
        v = read(source / "structure" / w / "verification.tsv")[0]
        rows = [r for r in rank_summary if r["readouts"] == "CDKF16" and r["witness"] == w]
        assert len(rows) == 2 and all(r["locally_identifiable_mechanisms"] == "14" for r in rows)
        assert v["passed"] == v["excludes_zero"] == "True"
        cert.append(
            [
                "Witness A" if w == "original" else "Witness B",
                "14 of 14",
                "14 of 14",
                src(f"structure/{w}/minor.tsv", "150 × 150 matrix")
                + " · "
                + src(f"structure/{w}/verification.tsv", "Independent interval check")
                + " · "
                + src(f"structural_inputs/{w}.tsv", "Parameters"),
            ]
        )
    sections.append(
        sect(
            "structure",
            "The joint structural result",
            """<p>With independent starting compositions, the calculation asks whether initial mixtures and observation parameters can cancel a change in mechanisms throughout the joint observation map. The strict-inheritance calculation conditions the starting states on the recorded donor chain and fixed root proxies.</p>
<p>Two verified interval minors establish the local result. Each uses rows from the 2N founder lineage, including flow at control A1, O1 A6, and O2 A6. The selected 150 derivative columns contain 132 initial-mixture, four observation, and 14 mechanism directions. The nonzero interval determinants certify a locally invertible block. The fixed Gaussian observation mapping is injective on normalized latent chromosome frequencies on the measured grid before the scoring floor.</p>"""
            + table(
                "Structural results",
                ("Point", "Free starting mixtures", "Strict donor inheritance", "Evidence"),
                cert,
                True,
            )
            + '<p class="small">The certificates apply near the two witnesses, given the event bindings and fixed flow measurement mapping. The derived mechanism rank describes idealized outputs. Precision with finite, noisy observations is evaluated below.</p>'
            + links(
                src("structural_comparison.tsv", "Four-readout structural audit table") if sealed and not context_support else
                context_artifact("joint_structural_results.tsv", "Four-readout structural audit table")
            ),
        )
    )

    obj = next(r for r in read(source / "objectives.tsv") if r["flow_samples"] == "16")
    fitrows = [
        (
            "Reference fit",
            *[f"{float(obj[k]):,.5f}" for k in ("loss", "count", "death", "kary", "flow")],
        )
    ]
    charts = "".join(
        svg_chart(name, [r for r in grid if r["parameter"] == name])
        for name in model.par.names[:14]
    )
    sections.append(
        sect(
            "fit",
            "Refitting the four-readout objective",
            """<p>Under strict donor inheritance, the joint objective combines the count model, death classification conditional on the matching count, chromosome histogram deviance, and one equally weighted Kullback–Leibler discrepancy per flow curve. Holding a mechanism fixed leaves the other active parameters free to refit. The profile rise is measured from the unrestricted fit below.</p>"""
            + table(
                "Joint objective components",
                ("Fit", "Objective", "Counts", "Death", "Karyotype", "Flow"),
                fitrows,
                True,
            )
            + f'<figure><figcaption><strong>All 14 four-readout profiles</strong>Horizontal coordinates use the registered parameter scaling. The vertical axis uses log(1 + rise), with objective units shown. Diamonds mark the mechanistic exact-zero tests. Crosses mark the eight supply-excluded grid values.</figcaption><div class="cards">{charts}</div></figure>'
            + links(
                src("F16_w1/profile_summary.tsv", "Frozen four-readout profile grid"),
                src("F16_w1/replay.tsv", "Independent score replay"),
            ),
        )
    )

    if sealed:
        sections.append(sealed_support_section(sides, points, sealed[2], artifact))
    else:
        rows = [
            [code(low["parameter"]), fmt(low["estimate"]), side_text(low), side_text(up)]
            for low, up in zip(sides[::2], sides[1::2])
        ]
        checks = [p for p in points if p.get("processed")]
        detail = [
            [
                code(p["parameter"]) + " = " + fmt(p["fixed_value"]),
                fmt(p["observed_rise"]),
                f'{p["verified"]} / {p["unresolved"]} / {p["unrun"]}',
                f'{float(p["p_lower"]):.3f}–{float(p["p_upper"]):.3f}',
                f'{float(p["mc_lower"]):.4f}–{float(p["mc_upper"]):.4f}',
                esc(p["decision"]),
            ]
            for p in checks
        ]
        nfinal = sum(r["status"] != "Unresolved" for r in sides)
        coverage = f"{nfinal} of 28 directions have a characterized endpoint or registered boundary."
        if not (run / "endpoint_search_complete.tsv").is_file():
            gate = read(run / "first_wave_gate.tsv") if (run / "first_wave_gate.tsv").is_file() else []
            finished = checks and all(int(row["unrun"]) == 0 for row in checks[:4])
            if any(r["passed"] == "True" for r in gate) and not finished:
                state = "First-wave checks are complete. Released anchors are being calibrated."
            elif (run / "anchor_results.tsv").is_file():
                state = "Endpoint search in progress. The table reflects the latest completed batches."
            else:
                state = "First-wave calibration in progress. Statistical endpoints remain open."
            coverage = f"{state} {coverage}"
        sections.append(
            sect(
                "support",
                "Support intervals conditional on the measured flow curves",
                """<p>For each fixed value, the restricted estimate generates counts with within-passage covariance, the matching conditional death classifications, and chromosome counts at the recorded specimen sizes. The 16 measured flow curves enter both refits unchanged. Each draw uses the same generated data in its restricted and unrestricted fits, with the full four-readout score in both.</p>
    <p>Each anchor has 199 registered pairs and a first-wave check after 25. The 5% pointwise decisions use both failure-inclusive tail bounds and exact-binomial Monte Carlo uncertainty. The signed objective difference is checked against nesting before accepting a pair. These intervals are conditional on the measured flow distributions and the fitted observation model.</p>"""
                + f'<p class="callout">{esc(coverage)} The target bracket width is 0.02 in registered coordinates. Wider spans and open sides remain visible.</p>'
                + f'<figure><figcaption><strong>Four-readout support and structural witnesses</strong>Teal line shows the sampled support nearest the fitted estimate. A dark diamond shows the estimate. Blue circles and violet squares show the two structural witnesses. Amber segments show retained–excluded spans. Open chevrons indicate unresolved directions. Points below each row are individual calibration decisions.</figcaption><div class="plot" tabindex="0">{interval_figure(sides,checks,witness)}</div></figure>'
                + table(
                    "All 28 endpoint directions",
                    ("Parameter", "Joint estimate", "Lower direction", "Upper direction"),
                    rows,
                    True,
                )
                + (
                    f'<details><summary>Pointwise calibration and Monte Carlo bounds</summary>{table("Anchor decisions",("Fixed value","Observed rise","Verified / unresolved / unrun","Tail bounds","95% MC envelope","Decision"),detail,True)}</details>'
                    if detail
                    else ""
                )
                + links(
                    artifact("interval_summary.tsv", "14-parameter interval table"),
                    artifact("endpoint_status.tsv", "28 endpoint directions"),
                    *([artifact("tested_values.tsv", "Calibrated fixed values")] if points else []),
                    *([artifact("snapshot_receipt.tsv", "RED publication snapshot")]
                      if (run / "snapshot_receipt.tsv").is_file() else []),
                ),
            )
        )

    if sensitivity is not None:
        sections.append(sensitivity_section(sensitivity, root, seed144, native, within))

    sections.append(
        sect(
            "interpretation",
            "What the experiment supports",
            ("""<p>Combining the four readouts constrains individual mechanism values even when the other active parameters can compensate. The statistical brackets bound the sampled support component next to the joint fit. Fitted domain boundaries place the reference estimate on the registered limit. Supported domain boundaries retain the limit value within the sampled component. The two structural witnesses address local distinguishability of the idealized joint output map.</p>""" if sealed else
            """<p>The four recorded assays provide distinct observations on the same cultured lineages. The practical endpoint table shows which individual values the joint fit can accommodate after compensating parameters are refitted. Any statistical bracket represents the sampled component adjacent to the fitted optimum. Reentry and unresolved tests are retained in the endpoint ledger.</p>""")
            + """<p>The flow-dependent conclusions require confirmation of the assigned terminal harvest, collection before transfer, the G0/G1 gate and DNA calibration. Gated event counts and the density processing record would support a resampling model for flow uncertainty. The count assay measures corrected visible objects. Direct viable growth requires compatible viable counts at seeding and harvest or a validated conversion from the count and classification assays.</p>""",
        )
    )

    more = [r for r in flow_register if r["series"] == "additional"]
    sections.append(
        sect(
            "appendix",
            "Appendix · Four additional flow samples",
            "<p>These profiles have no downstream seeding reference for the assigned harvest. The 16-sample fit was used to freeze predictions before a sensitivity refit incorporating these four curves.</p>"
            + table(
                "Additional flow records",
                ("Sample", "Assigned harvest", "Recorded harvest time"),
                [[code(r["sample"]), code(r["event"]), esc(r["harvest_time"])] for r in more],
                True,
            )
            + links(
                src("F16_w1/holdout_receipt.tsv", "Frozen prediction receipt"),
                src("F16_w1/predictions.tsv", "Predictions for all measured curves"),
                src("F20_w1/profile_summary.tsv", "Additional-sample sensitivity results"),
                href(
                    "invitro_joint_flow_observation_sources.svg",
                    "Calendar showing all 20 flow profiles",
                ),
            ),
        )
    )

    parts = [
        href("invitro_passage_structural_identifiability_v1.html", "V1 count-based report"),
        src("validation.tsv", "Four-readout model validations"),
    ]
    if (run / "first_wave_gate.tsv").exists():
        parts.append(artifact("first_wave_gate.tsv", "First-wave release checks"))
    if sealed:
        parts.extend([artifact("baseline_replay.tsv", "Independent V7 baseline replay"),
                      artifact("pbase_prior.sha256", "Prior endpoint evidence checksums"),
                      artifact("anchor_results.tsv", "Last fixed-value calibration"),
                      artifact("run_receipt.tsv", "Completed V7 calibration receipt")])
    elif (run / "anchor_results.tsv").exists():
        parts.append(artifact("anchor_results.tsv", "First calibration batch"))
    sections.append(
        sect(
            "evidence",
            "Verification and reproducibility",
            "<p>The figures are embedded for offline reading. The linked evidence uses paths relative to this report.</p>"
            + links(*parts),
        )
    )

    navigation_sections = list(SECTIONS)
    if sensitivity is not None:
        navigation_sections.insert(5, ("prediction-sensitivity", "Prediction sensitivity"))
    nav = "".join(
        f'<li><a href="#{key}" style="--chapter:--{key}">{esc(label)}</a></li>'
        for key, label in navigation_sections
    )
    names = ", ".join("--" + key for key, _ in navigation_sections)
    anchors = ",".join(f'body:has(#{key}:target) nav a[href="#{key}"]' for key, _ in navigation_sections)
    timeline = "".join(f"#{key}{{view-timeline-name:--{key}}}" for key, _ in navigation_sections)
    highlight = "color:#1e486f;background:#e4eef8;border-left-color:#315c8a;font-weight:750"
    navigation = f"""
@supports (animation-timeline:view()) and (timeline-scope:--chapter){{
.layout{{timeline-scope:{names}}}
main>section{{view-timeline-inset:32% calc(68% - 1px)}}
{timeline}nav a{{animation:reading auto linear;animation-timeline:var(--chapter);animation-range:cover}}@keyframes reading{{from,to{{{highlight}}}}}
}}
@supports not ((animation-timeline:view()) and (timeline-scope:--chapter)){{
body:not(:has(main section:target)) nav a[href="#question"],{anchors}{{{highlight}}}
}}
"""
    report = f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Joint culture identifiability | V7</title>
<style>{STYLE}{navigation}</style></head><body><header><strong>SUM-159 culture · Structural and practical identifiability · V7</strong></header>
<div class="layout"><aside><nav aria-label="Report sections"><h2>Contents</h2><ul>{nav}</ul></nav></aside>
<main>{"".join(sections)}</main></div></body></html>"""
    assert "<script" not in report.lower() and "/Users/" not in report
    draft = output.with_suffix(".html.tmp")
    draft.write_text(report, encoding="utf-8")
    draft.replace(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "run", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--evidence-root", type=Path)
    parser.add_argument("--sensitivity", type=Path)
    parser.add_argument("--seed144-comparison", type=Path)
    parser.add_argument("--native-range-comparison", type=Path)
    parser.add_argument("--within-environment", type=Path)
    parser.add_argument("--context-support", type=Path, help="Read observation and structural audit tables from a previous support snapshot")
    parser.add_argument("--published-support", action="store_true", help="Read a sealed or captured support snapshot")
    a = parser.parse_args()
    render(a.source.resolve(), a.run.resolve(), a.output.resolve(), evidence_root=a.evidence_root,
           sensitivity=a.sensitivity, published_support=a.published_support,
           seed144=a.seed144_comparison, native=a.native_range_comparison, within=a.within_environment,
           context_support=a.context_support)

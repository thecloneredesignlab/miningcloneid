"""Render static SVG summaries of the fixed-parameter sensitivity sweep."""

import argparse
from collections import defaultdict
from html import escape
from itertools import pairwise
from math import log1p
from pathlib import Path

from prediction_sensitivity import TOLERANCES
from records import read


COLORS = {"count": "#225687", "death": "#a64125", "karyotype": "#7454a3", "flow": "#137666"}
LABELS = {"count": "Count", "death": "Death", "karyotype": "Karyotype", "flow": "Flow"}


def line(x0, y0, x1, y1, color, width=1, dash=""):
    options = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<line x1="{x0:.2f}" y1="{y0:.2f}" x2="{x1:.2f}" y2="{y1:.2f}" '
            f'stroke="{color}" stroke-width="{width}"{options}/>')


def dot(x, y, color, radius=3):
    return f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{radius}" fill="{color}"/>'


def text(x, y, value, size=12, anchor="start"):
    return (f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" text-anchor="{anchor}" '
            f'fill="#284254">{escape(str(value))}</text>')


def svg(width, height, title, content):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" '
            f'role="img" aria-label="{escape(title, quote=True)}" font-family="Arial, sans-serif">'
            f'<title>{escape(title)}</title><rect width="{width}" height="{height}" fill="white"/>'
            f'{"".join(content)}</svg>')


def range_plot(banks, ranges, baseline):
    width = 920
    space = 24
    left, right = 147, 580
    height = 78 + space * len(banks)
    body = [
        text(left, 23, "Registered parameter coordinate", 12),
        text(603, 23, "Native range inside all four tolerances", 12),
    ]
    for u in (0, 0.25, 0.5, 0.75, 1):
        x = left + (right - left) * u
        body.extend([line(x, 49, x, height - 15, "#e0e9ed"), text(x, 44, f"{u:g}", 11, "middle")])
    for i, name in enumerate(banks):
        y = 65 + i * space
        lo, hi = (ranges[name, side] for side in ("Lower", "Upper"))
        x0, x1 = [left + (right - left) * float(p["inside_coordinate"]) for p in (lo, hi)]
        xc = left + (right - left) * baseline[name]
        lower = f'{float(lo["inside_value"]):.6g}'
        upper = f'{float(hi["inside_value"]):.6g}'
        label = lower + " (reference only)" if x0 == x1 else f"{lower} to {upper}"
        body += [
            text(15, y + 4, name, 12),
            line(left, y, right, y, "#d9e2e6"),
            line(x0, y, x1, y, "#137666", 5),
            dot(x0, y, "#137666", 3.2), dot(x1, y, "#137666", 3.2),
            f'<path d="M {xc:.2f},{y-5} l 5,5 l -5,5 l -5,-5 z" fill="#182e42"/>',
            text(603, y + 4, label, 12),
        ]
    return svg(width, height, "Sampled parameter ranges within all four prediction tolerances", body)


def curve_panel(rows, left, top, name, estimate):
    width, height = 438, 172
    data = [(float(r["coordinate"]), r) for r in rows]
    verified = [(x, r) for x, r in data if r["status"] == "Verified"]
    peak = max(float(r[k]) / TOLERANCES[k] for _, r in verified for k in TOLERANCES)
    ycap = log1p(max(2, peak) * 1.06)

    def x_at(u):
        return left + u * width

    def y_at(ratio):
        return top + height * (1 - log1p(ratio) / ycap)

    chart = [
        text(left, top - 13, name, 14),
        line(left, top + height, left + width, top + height, "#8197a5"),
        line(left, top, left, top + height, "#8197a5"),
    ]
    for ratio in (0, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 5000, 20000, 100000, 500000):
        if log1p(ratio) > ycap:
            break
        y = y_at(ratio)
        chart.append(text(left - 8, y + 4, f"{ratio:g}", 10, "end"))
        if ratio > 0:
            chart.append(line(left, y, left + width, y, "#697b89" if ratio == 1 else "#e2e9ed",
                              1, "5 4" if ratio == 1 else ""))
    chart.append(line(x_at(estimate), top, x_at(estimate), top + height, "#223b50", 1, "2 4"))
    for u in (0, 0.25, 0.5, 0.75, 1):
        point = next((r for x, r in data if x == u), None)
        if point is not None:
            chart.append(text(x_at(u), top + height + 17, f'{float(point["value"]):.4g}', 10, "middle"))
    for kind, color in COLORS.items():
        tolerance = TOLERANCES[kind]
        for (a, p), (b, q) in pairwise(data):
            if p["status"] == q["status"] == "Verified":
                chart.append(line(x_at(a), y_at(float(p[kind]) / tolerance),
                                  x_at(b), y_at(float(q[kind]) / tolerance), color, 1.55))
        chart.extend(dot(x_at(x), y_at(float(r[kind]) / tolerance), color, 1.5) for x, r in verified)
    for x, r in data:
        if r["status"] != "Verified":
            chart.append(line(x_at(x), top + height + 2, x_at(x), top + height + 7, "#a64125", 1.4))
    return chart


def curve_figure(banks, baseline):
    body = [text(51, 27, "Maximum sampled prediction change ÷ primary tolerance (log-scaled axis)", 14)]
    for c, (kind, color) in enumerate(COLORS.items()):
        x = 52 + c * 155
        body += [line(x, 50, x + 16, 50, color, 3), dot(x + 8, 50, color),
                 text(x + 22, 54, LABELS[kind], 12)]
    for i, (name, rows) in enumerate(banks.items()):
        body.extend(curve_panel(rows, 54 + (i % 2) * 520, 91 + (i // 2) * 230, name, baseline[name]))
    return svg(1060, 93 + 230 * ((len(banks) + 1) // 2), "Four prediction sensitivities by mechanism", body)


def figures(output, baseline_path):
    ranges = {(r["parameter"], r["side"]): r for r in read(output / "ranges.tsv")
              if r["readout"] == "joint" and float(r["tolerance_factor"]) == 1}
    banks = defaultdict(list)
    for row in read(output / "point_summary.tsv"):
        if (row["parameter"], "Lower") in ranges:
            banks[row["parameter"]].append(row)
    best, = read(baseline_path)
    baseline = {name: float(best["x_" + name]) for name in banks}
    (output / "prediction_sensitivity_ranges.svg").write_text(range_plot(banks, ranges, baseline), encoding="utf-8")
    (output / "prediction_sensitivity_curves.svg").write_text(curve_figure(banks, baseline), encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("baseline", type=Path)
    args = parser.parse_args()
    figures(args.output, args.baseline)

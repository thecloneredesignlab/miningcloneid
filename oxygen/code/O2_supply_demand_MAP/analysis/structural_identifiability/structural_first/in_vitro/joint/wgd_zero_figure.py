"""Draw the observed WGD contrast from the anonymized TSV deliverables."""

import argparse
from html import escape
from math import log10
from pathlib import Path

from records import read


COLORS = {"observed": "#545b65", "zero": "#b65124", "full": "#126881"}
LABELS = {"observed": "Measured", "zero": "WGD fixed at zero", "full": "WGD free"}


def text(x, y, value, size=15, anchor="start", color="#1e2934"):
    return (f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" '
            f'text-anchor="{anchor}">{escape(str(value))}</text>')


def line(x0, y0, x1, y1, color, width=1):
    return f'<path d="M{x0:g},{y0:g}L{x1:g},{y1:g}" stroke="{color}" stroke-width="{width}"/>'


def axes(svg, x, y, xmin, xmax, ymin, ymax, xticks, yticks, xfmt, yfmt):
    dx, dy = 340, 198
    px = lambda v: x + dx * (v - xmin) / (xmax - xmin)
    py = lambda v: y + dy * (ymax - v) / (ymax - ymin)
    for v in yticks:
        svg.extend([line(x, py(v), x + dx, py(v), "#dde3e8"), text(x - 7, py(v) + 4, yfmt(v), 12, "end")])
    for v in xticks:
        svg.extend([line(px(v), y + dy, px(v), y + dy + 4, "#83909d"), text(px(v), y + dy + 19, xfmt(v), 12, "middle")])
    svg.append(line(x, y + dy, x + dx, y + dy, "#83909d"))
    return px, py


def scatter(svg, samples, readout, x, y):
    rows = [r for r in samples if r["readout"] == readout]
    is_count = readout == "count"
    transform = (lambda s: log10(float(s))) if is_count else (lambda s: 100 * float(s))
    domain = [transform(r[k]) for r in rows for k in COLORS]
    lo, hi = min(domain), max(domain)
    fmt = (lambda v: f"{v:.1f}") if is_count else (lambda v: f"{v:.0f}%")
    ticks = [lo + i * (hi - lo) / 4 for i in range(5)]
    px, py = axes(svg, x, y, lo, hi, lo, hi, ticks, ticks, fmt, fmt)
    svg.append(line(px(lo), py(lo), px(hi), py(hi), "#83909d", 1.2))
    for k in ("full", "zero"):
        for row in rows:
            a, b = px(transform(row["observed"])), py(transform(row[k]))
            svg.append(f'<circle cx="{a:.2f}" cy="{b:.2f}" r="2.2" fill="{COLORS[k]}" opacity="0.55"/>')
    label = "log10 visible-object count" if is_count else "dead fraction"
    svg.extend([text(x, y - 18, f"{'Counts' if is_count else 'Death classification'} ({len(rows)})", 18),
                text(x + 170, y + 239, f"Measured {label}", 13, "middle"),
                text(x, y - 4, f"Predicted {label}", 12)])


def overlay(svg, distributions, summary, readout, x, y):
    sample = summary[readout]["maximum_sample"]
    rows = [r for r in distributions if r["readout"] == readout and r["sample"] == sample]
    lo, hi = float(rows[0]["coordinate"]), float(rows[-1]["coordinate"])
    top = max(float(r[k]) for r in rows for k in COLORS)
    px, py = axes(svg, x, y, lo, hi, 0, top * 1.05, [lo + i * (hi - lo) / 4 for i in range(5)],
                  [top * i / 4 for i in range(5)], lambda v: f"{v:g}", lambda v: f"{v:.2g}")
    for k in COLORS:
        points = " ".join(f'{px(float(r["coordinate"])):.2f},{py(float(r[k])):.2f}' for r in rows)
        svg.append(f'<polyline points="{points}" fill="none" stroke="{COLORS[k]}" stroke-width="1.7"/>')
    label = "Chromosome count" if readout == "karyotype" else "Ploidy"
    svg.extend([text(x, y - 18, f"{readout.capitalize()} {sample}", 18),
                text(x, y - 4, "Probability per bin", 12),
                text(x + 170, y + 239, label, 13, "middle")])


def render(folder):
    samples = read(folder / "sample_predictions.tsv")
    distributions = read(folder / "distribution_predictions.tsv")
    summary = {r["readout"]: r for r in read(folder / "readout_summary.tsv")}
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 890 687" role="img" '
           'aria-labelledby="title desc" font-family="Arial, sans-serif">',
           '<title id="title">Observed four-readout exact-zero WGD contrast</title>',
           '<desc id="desc">Counts and dead fraction for all samples; distributions for the '
           'karyotype and flow samples that changed most between the two fits.</desc>',
           '<rect width="890" height="687" fill="#ffffff"/>',
           text(49, 39, "Four-readout fit with and without the WGD transition", 25),
           text(49, 64, "Fixed V7 passage design and 16 primary flow curves", 14)]
    for i, kind in enumerate(COLORS):
        x = 49 + 215 * i
        svg.extend([line(x, 87, x + 20, 87, COLORS[kind], 3), text(x + 26, 92, LABELS[kind], 13)])
    scatter(svg, samples, "count", 75, 139)
    scatter(svg, samples, "death", 516, 139)
    overlay(svg, distributions, summary, "karyotype", 75, 422)
    overlay(svg, distributions, summary, "flow", 516, 422)
    (folder / "readout_comparison.svg").write_text("\n".join(svg + ["</svg>", ""]))


def report(folder):
    final = folder / "final_decision.tsv"
    scores = {r["component"]: r for r in read(folder / "scores.tsv")}
    estimates = {r["parameter"]: r for r in read(folder / "parameters.tsv")}
    joint = scores["joint"]
    lines = [
        "# Exact-zero WGD test under the V7 four-readout design", "",
        "The comparison holds the V7 passage schedule, measured founder mixtures, strict donor "
        "inheritance, donor-supply inequalities and readout weights fixed. The full fit admits "
        "`p_wgd` from zero to 0.001. The null fixes it at literal zero. Both refit the remaining "
        "13 mechanisms and seven observation parameters and profile the count error scale.", "",
        f"The full fit estimates `p_wgd` at {float(estimates['p_wgd']['full']):.9g}. "
        f"The observed score increase on removing WGD is {float(joint['zero_minus_full']):.8g}.", "",
        "## Observed scores", "",
        "| Component | WGD fixed at zero | WGD free | Zero minus free |",
        "|---|---:|---:|---:|",
    ]
    for name in ("count", "death", "kary", "flow", "joint"):
        row = scores[name]
        lines.append(f"| {name} | {float(row['zero']):.7g} | {float(row['full']):.7g} | {float(row['zero_minus_full']):.7g} |")
    lines += ["", "## Prediction changes", "",
              "| Readout | Above tolerance | Maximum change | Largest-change sample |",
              "|---|---:|---:|---|"]
    for row in read(folder / "readout_summary.tsv"):
        lines.append(f"| {row['readout']} | {row['above_tolerance']}/{row['samples']} | "
                     f"{float(row['maximum_change']):.5g} | {row['maximum_sample']} |")
    lines += ["", "Changes are relative for corrected visible-object counts, absolute probability "
              "differences for death classification, and total variation for karyotype and flow. "
              "The observed-versus-predicted plot is in [readout_comparison.svg](readout_comparison.svg). "
              "The complete sample-level comparisons and distribution overlays can be reconstructed "
              "from [sample_predictions.tsv](sample_predictions.tsv) and "
              "[distribution_predictions.tsv](distribution_predictions.tsv).", "",
              "## Conditional bootstrap calibration", "",
              "The fitted null generates paired count, death-classification and karyotype draws. "
              "The same 16 observed flow curves contribute to both fits in every pair. The test "
              "conditions on these curves and the current sampling and gating interpretation. "
              "Missing or unresolved pairs enter at both worst-case extremes. The exact-binomial "
              "Monte Carlo bounds use a familywise 0.05 error budget across three planned sample sizes.", ""]
    if final.exists():
        row, = read(final)
        conclusion = {
            "exclude_zero": "The V7 observations support retaining WGD under the tested conditions.",
            "retain_zero": "The no-WGD model remains compatible with the V7 observations under the tested conditions.",
            "inconclusive": "The available calibrated result remains inconclusive.",
        }[row["decision"]]
        lines += [conclusion, "", f"At {row['total']} scheduled pairs, {row['verified']} pairs verified, "
                  f"{row['exceedances']} reached or exceeded the observed score rise, and "
                  f"{int(row['unresolved']) + int(row['no_receipt'])} lacked a verified statistic. "
                  f"The add-one tail bounds were [{float(row['tail_lower']):.6g}, "
                  f"{float(row['tail_upper']):.6g}], and the simultaneous Monte Carlo bounds were "
                  f"[{float(row['mc_lower']):.6g}, {float(row['mc_upper']):.6g}].", "",
                  "See [final_decision.tsv](final_decision.tsv) and the checkpoint ledgers.", ""]
    else:
        lines += ["The observed fits have passed. The bootstrap decision is pending.", ""]
    tmp = folder / "REPORT.md.tmp"
    tmp.write_text("\n".join(lines))
    tmp.replace(folder / "REPORT.md")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    folder = parser.parse_args().folder
    render(folder)
    report(folder)

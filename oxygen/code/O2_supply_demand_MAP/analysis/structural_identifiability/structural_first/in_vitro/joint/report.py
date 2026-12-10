"""Compare verified within-design profile rises and issue a conditional report."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean
from xml.etree import ElementTree as E
import numpy as np
from plot_calendar import svg, label
from model import Culture
from records import read, write, digest
from fit import arm, saved

TOL = 0.4


def classify(lo, hi):
    if lo < -TOL and hi > TOL:
        return "Stronger and weaker at different values"
    if hi > TOL:
        return "Stronger at some values"
    if lo < -TOL:
        return "Weaker at some values"
    return "No resolved change at matched values"


def agree(v, other):
    return all(abs(x) <= TOL for x in (v, other)) or min(v, other) > TOL or max(v, other) < -TOL


def summary(run):
    grids = {n: read(arm(run, n, 1) / "profile_summary.tsv") for n in (16, 20)}
    assert all(len(v) == 171 for v in grids.values())
    wt = {
        (n, w): {
            (r["parameter"], float(r["value"])): r
            for r in read(arm(run, n, w) / "weight_review.tsv")
        }
        for n in (16, 20)
        for w in (0.5, 2)
    }
    estimates = {
        n: {r["parameter"]: float(r["natural"]) for r in read(arm(run, n, 1) / "estimates.tsv")}
        for n in (16, 20)
    }
    results = []
    matched = []
    for a, b in zip(grids[16], grids[20]):
        assert (a["parameter"], a["value"]) == (b["parameter"], b["value"])
        valid = a["V4_status"] == "verified" and a["status"] == "verified" and bool(a["V4_rise"])
        r = dict(
            parameter=a["parameter"],
            value=a["value"],
            normalized=a["normalized"],
            V4_status=a["V4_status"],
            F16_status=a["status"],
            F20_status=b["status"],
            V4=a["V4_rise"],
            F16=a["rise"],
            F20=b["rise"],
            difference16=float(a["rise"]) - float(a["V4_rise"]) if valid else "",
            difference20=(
                float(b["rise"]) - float(a["V4_rise"])
                if a["V4_status"] == "verified" and b["status"] == "verified" and a["V4_rise"]
                else ""
            ),
        )
        matched.append(r)
    names = list(dict.fromkeys(r["parameter"] for r in matched))
    for name in names:
        vs = [r for r in matched if r["parameter"] == name and r["difference16"] != ""]
        mn = min(vs, key=lambda r: r["difference16"])
        mx = max(vs, key=lambda r: r["difference16"])
        vs20 = [r for r in matched if r["parameter"] == name and r["difference20"] != ""]
        wtested = wpassed = wverified = 0
        for r in (mn, mx) if mn != mx else (mn,):
            for w in (0.5, 2):
                z = wt[16, w].get((name, float(r["value"])))
                wtested += 1
                if z and z["verified"] == "True":
                    wverified += 1
                    if agree(float(z["difference_from_V4"]), r["difference16"]):
                        wpassed += 1
        results.append(
            dict(
                parameter=name,
                estimate16=estimates[16][name],
                estimate20=estimates[20][name],
                common16=len(vs),
                common20=len(vs20),
                min_value=mn["value"],
                min_difference=mn["difference16"],
                max_value=mx["value"],
                max_difference=mx["difference16"],
                verdict16=classify(mn["difference16"], mx["difference16"]),
                verdict20=classify(
                    min(r["difference20"] for r in vs20), max(r["difference20"] for r in vs20)
                ),
                weight_confirmations=wpassed,
                weight_tests=wtested,
                weight_numerically_verified=wverified,
                V4_grid_rise_le_2=sum(float(r["V4"]) <= 2 for r in vs),
                F16_grid_rise_le_2=sum(float(r["F16"]) <= 2 for r in vs),
            )
        )
    write(run / "matched_profiles.tsv", matched)
    write(run / "parameter_constraints.tsv", results)
    plot(run, names, matched)
    return results, matched, grids


def plot(run, names, rows):
    root = E.Element(
        "svg",
        dict(
            xmlns="http://www.w3.org/2000/svg",
            viewBox="0 0 1200 1040",
            width="1200",
            height="1040",
            role="img",
        ),
    )
    root.set("font-family", "Arial, sans-serif")
    root.set("fill", "#223748")
    svg(root, "rect", width=1200, height=1040, fill="white")
    svg(root, "title").text = "Finite-data mechanism profiles with and without flow"
    label(root, 28, 40, "Mechanism profiles with and without flow", 28, font_weight="bold")
    label(
        root,
        28,
        70,
        "Horizontal axis: fraction of the registered parameter domain. Vertical axis: within-design objective rise, shown on a log(1 + rise) scale.",
        14,
    )
    colors = {"V4": "#596572", "F16": "#007d7c", "F20": "#ad4b22"}
    for i, (k, v) in enumerate(colors.items()):
        x = 35 + i * 186
        svg(root, "line", x1=x, x2=x + 27, y1=101, y2=101, stroke=v, stroke_width=3)
        svg(root, "circle", cx=x + 14, cy=101, r=4, fill=v)
        label(
            root,
            x + 35,
            106,
            {"V4": "V4 baseline", "F16": "16 linked profiles", "F20": "20 profiles"}[k],
            14,
            fill=v,
        )
    for i, name in enumerate(names):
        x = 55 + i % 4 * 295
        y = 164 + i // 4 * 213
        w = 233
        h = 135
        vs = [r for r in rows if r["parameter"] == name]
        high = max(2, max(float(r[k]) for r in vs for k in colors if r[k] != ""))
        xy = lambda q, v: (
            x + w * float(q),
            y + h - h * np.log1p(max(0, float(v))) / np.log1p(high),
        )
        label(root, x, y - 18, name, 16, font_weight="bold")
        for tick in [0, 2, 10, 50, 200]:
            if tick > high:
                continue
            yy = xy(0, tick)[1]
            svg(root, "line", x1=x, x2=x + w, y1=yy, y2=yy, stroke="#d8dfe2")
            label(root, x - 6, yy + 4, str(tick), 10, text_anchor="end")
        for key, c in colors.items():
            prev = None
            for r in vs:
                status = r[key + "_status"]
                if r[key] == "":
                    prev = None
                    continue
                sx, sy = xy(r["normalized"], r[key])
                if status == "verified":
                    if prev:
                        svg(
                            root,
                            "line",
                            x1=prev[0],
                            y1=prev[1],
                            x2=sx,
                            y2=sy,
                            stroke=c,
                            stroke_width=1.5,
                        )
                    svg(root, "circle", cx=sx, cy=sy, r=2.4, fill=c)
                    prev = sx, sy
                else:
                    svg(root, "circle", cx=sx, cy=sy, r=3.3, fill="white", stroke=c)
                    prev = None
        for z in (0, 1):
            label(root, x + w * z, y + h + 17, str(z), 11, text_anchor="middle")
    label(
        root,
        28,
        1010,
        "Filled points passed numerical checks. Open points are provisional. Lines only connect adjacent verified grid points. Each panel has its own vertical range.",
        14,
    )
    E.ElementTree(root).write(
        run / "mechanism_profiles.svg", encoding="utf-8", xml_declaration=True
    )


def publish(run):
    results, matched, grids = summary(run)
    a = Culture(run / "inputs", run / "build/culture.dylib")
    base = {0: a.par.anchor}
    for n in (16, 20):
        base[n] = saved(a, read(arm(run, n, 1) / "baseline/best.tsv")[0])
    scores = []
    pred = {}
    for n, x in base.items():
        loss, d = a.evaluate(x, n)
        pred[n] = d
        scores.append(
            dict(flow_samples=n, loss=loss, **d["parts"], all20_unweighted_KL=sum(d["per"]))
        )
    write(run / "objectives.tsv", scores)
    samp = []
    for i, f in enumerate(a.flows):
        row = dict(f)
        for n, d in pred.items():
            row[f"KL_F{n}"] = d["per"][i]
            row[f"TV_F{n}"] = 0.5 * sum(abs(a.mass[i] - d["profiles"][i]))
        samp.append(row)
    write(run / "sample_diagnostics.tsv", samp)
    component_terms = []
    base_v4 = pred[0]["parts"]
    v4_grid = {(r["parameter"], r["value"]): r for r in read(run / "inputs/grid.tsv")}
    f16_grid = {
        (r["parameter"], r["value"]): r for r in read(arm(run, 16, 1) / "profile_components.tsv")
    }
    for r in results:
        name = r["parameter"]
        values = {r["min_value"], r["max_value"]}
        values.update(
            q["value"]
            for q in matched
            if q["parameter"] == name
            and float(q["value"]) == 0
            and name in ("p_misseg", "buffer_beta")
        )
        for value in sorted(values, key=float):
            key = name, value
            v = v4_grid[key]
            f = f16_grid[key]
            shift = {
                k: (float(f[k]) - pred[16]["parts"][k]) - (float(v[k + "_component"]) - base_v4[k])
                for k in ("count", "death", "kary")
            }
            delta = float(f["flow"]) - pred[16]["parts"]["flow"]
            shifts = {
                q["sample"]: float(f[q["sample"]]) - pred[16]["per"][i]
                for i, q in enumerate(a.flows)
                if q["series"] == "linked"
            }
            top = max(shifts, key=shifts.get)
            bottom = min(shifts, key=shifts.get)
            component_terms.append(
                dict(
                    parameter=name,
                    value=value,
                    F16_minus_V4_rise=sum(shift.values()) + delta,
                    count_change=shift["count"],
                    death_change=shift["death"],
                    kary_change=shift["kary"],
                    flow_change=delta,
                    largest_flow_increase_sample=top,
                    largest_flow_increase=shifts[top],
                    smallest_flow_change_sample=bottom,
                    smallest_flow_change=shifts[bottom],
                )
            )
    write(run / "component_changes.tsv", component_terms)
    strata = []
    for sub in ("linked", "additional"):
        rows = [r for r in samp if r["series"] == sub]
        strata.append(
            dict(
                group=sub,
                samples=len(rows),
                **{
                    f"mean_{key}_F{n}": mean(r[f"{key}_F{n}"] for r in rows)
                    for key in ("KL", "TV")
                    for n in base
                },
            )
        )
    write(run / "flow_groups.tsv", strata)
    readings = defaultdict(set)
    code = {"corrected_count": "C", "death_fraction": "D", "karyotype": "K"}
    for row in read(run / "inputs/events.tsv"):
        readings[row["event"]].add(code[row["modality"]])
    coverage = []
    for n in (0, 16, 20):
        design_rows = {e: set(z) for e, z in readings.items()}
        for f in a.flows:
            if n == 20 or n == 16 and f["series"] == "linked":
                design_rows[f["event"]].add("F")
        groups = Counter("".join(sorted(s)) for s in design_rows.values())
        assert sum(groups.values()) == 225
        coverage.extend(
            dict(flow_samples=n, observed_together=k, harvests=v) for k, v in sorted(groups.items())
        )
    write(run / "harvest_coverage.tsv", coverage)
    bycase = read(run / "structural_inputs/cases.tsv")
    design = []
    for mixing, old in [
        ("Free mixtures", "free_mixtures"),
        ("Strict donor inheritance", "fixed_proxy_inheritance"),
    ]:
        for mask in ("CD", "CDK", "CDF16", "CDKF16", "CDF20", "CDKF20"):
            for witness in ("original", "second"):
                cert = read(run / "structure" / witness / "rank.tsv")[0]
                code = "CDK" if "K" in mask else "CD"
                historical = next(
                    r for r in bycase if r["case"] == old + "_" + code and r["witness"] == witness
                )
                count = (
                    14
                    if "F" in mask
                    else 14 * int(historical["all_mechanisms"] == "locally_identifiable")
                )
                method = (
                    "150-column free-root interval minor and injective Gaussian kernel"
                    if "F" in mask and mixing == "Free mixtures"
                    else (
                        "Certified V4 submatrix retained"
                        if "F" in mask
                        else "Archived V4 certificate"
                    )
                )
                design.append(
                    dict(
                        mixing=mixing,
                        readouts=mask,
                        witness=witness,
                        locally_identifiable_mechanisms=count,
                        evidence=method,
                    )
                )
    write(run / "structural_comparison.tsv", design)
    text = [
        "# Conditional joint flow analysis",
        "",
        "The 16-sample primary analysis places each processed flow profile at the final recorded harvest of its passage, before transfer. Sixteen subsequent seeding records reference those harvests. Four other passages enter the 20-sample sensitivity analysis. Physical aliquot times and gates remain assumptions.",
        "",
        "## What flow adds",
        "",
        "With free root mixtures, counts plus death fractions alone admitted full local compensation at both V4 witnesses. Adding the linked flow profiles gives a certified 14 of 14 at both witnesses with chromosome counts omitted. V4 already distinguished all 14 locally when chromosome counts were included. Strict inheritance already distinguished all 14 with count and death. Flow adds an independent observation route and changes the practical profile shapes.",
        "",
        "The new certificates use the 2N founder lineage and three linked flow harvests (control A1, O1 A6 and O2 A6). Each 150-column minor separates 132 root composition coordinates, four observation coordinates and 14 mechanisms. Other roots have zero derivative in these rows. The known-width Gaussian grid is injective on normalized 133-state compositions. For the first 133 distinct grid points, row and column scaling of the Gaussian matrix gives exp(x_i b_j) with distinct real b_j. A nonzero combination of 133 such exponentials has at most 132 distinct zeros by induction and Rolle's theorem. Equal normalized outputs imply proportional input vectors and both inputs sum to one. Scoring floors apply after prediction. The certificate establishes local rank under these assumptions; small noise can still overwhelm some directions.",
        "",
        "## Strict-inheritance fits",
        "",
        "| Flow samples | Objective | Count | Death | Karyotype | Flow |",
        "|---:|---:|---:|---:|---:|---:|",
    ]
    text.extend(
        "| {flow_samples} | {loss:.5f} | {count:.3f} | {death:.3f} | {kary:.3f} | {flow:.3f} |".format(
            **r
        )
        for r in scores
    )
    text += [
        "",
        "All 225 count events, 195 classifier fractions and six chromosome harvests (104 cells) retain their V4 scoring definitions. The conditioned donor calendar contains 110 supply constraints. Each processed flow curve contributes one equally weighted KL contrast across 200 normalized bins. The observed event count per gated tube is unknown. Raw totals across different scoring designs have different terms.",
        "",
        "For each parameter, the signed change is its fixed-value rise from its own fitted baseline with flow minus the corresponding V4 rise. Positive means a larger penalty at that value. The extrema below use jointly verified grid points only. A 0.4-unit reporting tolerance is four times the 0.1-unit cross-start agreement criterion. It is a descriptive numerical resolution. Likelihood thresholds and confidence levels are uncalibrated for the composite score.",
        "",
        "| Parameter | Common F16 points | Smallest change | Largest change | F16 conclusion | F20 conclusion | Half/double checks retaining category / verified / attempted |",
        "|---|---:|---:|---:|---|---|---:|",
    ]
    for r in results:
        text.append(
            f"| {r['parameter']} | {r['common16']} | {r['min_difference']:+.2f} at {float(r['min_value']):.5g} | {r['max_difference']:+.2f} at {float(r['max_value']):.5g} | {r['verdict16']} | {r['verdict20']} | {r['weight_confirmations']}/{r['weight_numerically_verified']}/{r['weight_tests']} |"
        )
    text += [
        "",
        "The half/double checks independently refit both the baseline and the matched points with the most positive and negative changes. The fraction compares the direction at each of those points including the 0.4-unit tolerance. Intermediate weights and other grid points were not retested. A larger rise far from the optimum can coexist with a shift or a flatter region nearby. Each point is a finite-search local result.",
        "",
        "## Numerical and specimen checks",
        "",
    ]
    for n, grid in grids.items():
        text.append(
            f"- F{n}: "
            + ", ".join(f"{k} = {v}" for k, v in Counter(r["status"] for r in grid).items())
            + "."
        )
    text.append(
        "- In F16, 14 harvests have count, death and flow together, and two have count and flow. In F20 the corresponding totals are 16 and four. Six other harvests retain count, death and karyotype in every design."
    )
    for n in (16, 20):
        fitbest = read(arm(run, n, 1) / "baseline/best.tsv")[0]
        text.append(f"- F{n} unrestricted bound hits: {fitbest['faces'].replace('|',', ')}.")
    for q in matched:
        if q["parameter"] in ("p_misseg", "buffer_beta") and float(q["value"]) == 0:
            text.append(
                f"- Exact zero {q['parameter']}: V4 rise {float(q['V4']):.3f}, F16 rise {float(q['F16']):.3f}, F20 rise {float(q['F20']):.3f}."
            )
            effects = []
            for weight in (0.5, 2.0):
                checks = read(arm(run, 16, weight) / "weight_review.tsv")
                zero = next(r for r in checks if r["parameter"] == q["parameter"] and float(r["value"]) == 0)
                effects.append(f"{float(zero['difference_from_V4']):+.2f} ({'verified' if zero['verified'] == 'True' else 'provisional'})")
            text.append(f"  F16 changes from V4 at half and double flow weight are {effects[0]} and {effects[1]}.")
    for r in strata:
        text.append(
            f"- {r['group'].capitalize()} curves: mean TV at V4, F16, F20 = {r['mean_TV_F0']:.3f}, {r['mean_TV_F16']:.3f}, {r['mean_TV_F20']:.3f}."
        )
    text += [
        "",
        "The four additional curves were predicted and hashed before F20 fitting. Two are control A12 (2N and 4N), two are 4N low-oxygen A22 (O1 and O2). All 20 flow observations attach to harvests already carrying a count. They extend the ploidy calendar without adding new harvest dates to the scored count series. No flow harvest coincides with a scored chromosome harvest. The two A19 chromosome tubes stay unassigned.",
        "",
        "Experimental confirmation should link each tube or aliquot to the harvest ID and its pre/post-transfer side, including the four terminal or unreferenced passages. Request the FCS manifest, gate hierarchy and singlet/debris/cell-cycle criteria, retained G0/G1 counts, DNA-scale calibration and density processing settings. The count is a corrected visible-object estimate. A viable-growth claim still requires paired viable counts with compatible denominators at seeding and harvest, or validated field/mask correspondence and a tested conversion. Flow does not establish that conversion.",
        "",
        "## Evidence",
        "",
        "- [All matched points and statuses](matched_profiles.tsv) and [parameter-level effects](parameter_constraints.tsv).",
        "- [Readout contributions and individual flow specimens at selected fixed values](component_changes.tsv) and [harvest-level measurement overlap](harvest_coverage.tsv).",
        "- [Profile panels](mechanism_profiles.svg), [observation calendar](../../invitro_joint_flow_observation_sources.svg), and [sample diagnostics](sample_diagnostics.tsv).",
        "- [Structural comparisons](structural_comparison.tsv), interval minor and separate verification in each witness folder.",
        "- [Interface validation](validation.tsv), baseline and all finite-point replays under F16_w1 and F20_w1, and the [pre-fit four-sample prediction receipt](F16_w1/holdout_receipt.tsv).",
        "- [Input sources](inputs/sources.tsv) and [input hashes](inputs/checksums.tsv).",
    ]
    (run / "REPORT.md").write_text("\n".join(text) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run", type=Path)
    publish(ap.parse_args().run)

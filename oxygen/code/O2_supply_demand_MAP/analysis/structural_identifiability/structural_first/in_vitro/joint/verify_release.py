"""Seal the completed, local, conditional analysis and its code/data receipts."""

from collections import Counter
from pathlib import Path
import argparse
import sys
from xml.etree import ElementTree as ET
import numpy as np
import scipy
import flint
from records import read, write, digest


def seal(run, calendar):
    source = Path(__file__).resolve().parent
    tests = []

    def require(label, condition):
        tests.append(dict(check=label, passed=bool(condition)))
        if not condition:
            raise ValueError(label)

    for name in ("validation", "isolation", "isolated_validation"):
        require(name, all(r["passed"] == "True" for r in read(run / (name + ".tsv"))))
    for r in read(run / "inputs/checksums.tsv"):
        require("Input " + r["file"], digest(run / "inputs" / r["file"]) == r["sha256"])
    for r in read(run / "structural_inputs/checksums.tsv"):
        require(
            "Structural input " + r["file"],
            digest(run / "structural_inputs" / r["file"]) == r["sha256"],
        )
    for name in ("original", "second"):
        f = run / "structure" / name
        r = read(f / "verification.tsv")[0]
        require(
            name + " certified rank",
            r["excludes_zero"] == "True"
            and r["passed"] == "True"
            and digest(f / "minor.tsv") == r["sha256"]
            and read(f / "rank.tsv")[0]["mechanisms"] == "14",
        )
    m = read(run / "matched_profiles.tsv")
    t = read(run / "parameter_constraints.tsv")
    require(
        "14 mechanisms and 171 matched design rows",
        len(t) == 14 and len(m) == 171 and len({(r["parameter"], r["value"]) for r in m}) == 171,
    )
    for n in (16, 20):
        f = run / f"F{n}_w1"
        require(
            "All finite F" + str(n) + " scores replayed independently",
            len(read(f / "replay.tsv")) == 1 + sum(bool(r["F" + str(n)]) for r in m)
            and all(
                max(float(r["max_component_difference"]), float(r["stored_error"])) <= 1e-6
                and float(r["margin"]) >= 0
                for r in read(f / "replay.tsv")
            ),
        )
        dirs = read(f / "local_directions.tsv")
        require(
            "Feasible direction check F" + str(n),
            all(float(r["change"]) >= -0.10 for r in dirs if r["feasible"] == "True")
            and len(set(r["target"] for r in dirs)) == 3,
        )
        require(
            "Two literal zero profiles F" + str(n),
            sum(
                float(r["value"]) == 0
                and r["parameter"] in ("buffer_beta", "p_misseg")
                and r[f"F{n}_status"] == "verified"
                for r in m
            )
            == 2,
        )
        for w in (0.5, 2):
            rows = read(run / f"F{n}_w{w:g}" / "weight_review.tsv")
            require(
                f"Weight review F{n}, {w}",
                len({r["parameter"] for r in rows}) == 14
                and all(not r["loss"] or float(r["rise"]) >= -1e-6 for r in rows),
            )
    prediction = run / "F16_w1/predictions.tsv"
    require(
        "Four held-out specimens sealed",
        digest(prediction) == read(run / "F16_w1/holdout_receipt.tsv")[0]["sha256"]
        and len({r["sample"] for r in read(prediction) if r["in_score"] == "False"}) == 4,
    )
    markers = ET.parse(calendar).getroot()
    require(
        "225 unique event markers",
        len({r.get("data-event") for r in markers.iter() if r.get("data-event")}) == 225,
    )
    require(
        "20 unique flow markers",
        len({r.get("data-flow") for r in markers.iter() if r.get("data-flow")}) == 20,
    )
    require(
        "Profile figure", ET.parse(run / "mechanism_profiles.svg").getroot().tag.endswith("svg")
    )
    require(
        "English-text project artifact formats",
        not any(
            p.suffix.lower() in (".json", ".jsonl", ".js", ".java", ".class", ".jar")
            for path in (run, source)
            for p in path.rglob("*")
        ),
    )
    write(run / "delivery_checks.tsv", tests)
    usage = []
    for folder in sorted(run.glob("F*_w*")):
        fits = []
        for p in sorted(folder.glob("*/*.tsv")):
            if p.name == "attempts.tsv" or p.name.startswith("point_"):
                fits.extend(read(p))
        usage.append(
            dict(
                design=folder.name,
                search_attempts=len(fits),
                optimizer_objective_calls=sum(int(r["calls"]) for r in fits),
                fit_process_cpu_hours=sum(float(r["cpu"]) for r in fits) / 3600,
            )
        )
    write(run / "compute.tsv", usage)
    write(
        run / "software.tsv",
        [
            dict(package=k, version=v)
            for k, v in [
                ("Python", sys.version.split()[0]),
                ("NumPy", np.__version__),
                ("SciPy", scipy.__version__),
                ("python-flint", flint.__version__),
            ]
        ],
    )
    write(
        run / "source_hashes.tsv",
        [dict(file=p.name, sha256=digest(p)) for p in sorted(source.iterdir()) if p.is_file()],
    )
    write(
        run / "result_hashes.tsv",
        [
            dict(file=str(p.relative_to(run)), sha256=digest(p))
            for p in sorted(run.rglob("*"))
            if p.is_file() and p.name != "result_hashes.tsv"
        ],
    )
    print(f"{len(tests)} delivery checks passed", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run", type=Path)
    ap.add_argument("calendar", type=Path)
    a = ap.parse_args()
    seal(a.run, a.calendar)

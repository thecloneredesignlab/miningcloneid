"""Freeze data only. All project code used by subsequent stages lives beside this file."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path
from shutil import copyfile
from openpyxl import load_workbook
from records import digest, read, write


def freeze(archive, figure_source, grid_path, output):
    output.mkdir(parents=True, exist_ok=False)
    design = archive / "20261122_in_vitro_joint_structural_steps01_03_01"
    profiles = archive / "20261123_experimental_joint_all_mechanism_profiles_01"
    diamond = archive / "20261125_joint_fitted_diamond_01"
    checklist = archive / "20261125_flow_collection_checklist.xlsx"
    receipts = []

    def receipt(p):
        receipts.append(dict(source=str(p.resolve()), sha256=digest(p)))
        return p

    for name, source in {
        "passages": design / "passage_graph.tsv",
        "events": design / "event_mask.tsv",
        "cells": archive / "20261119_experimental_karyotype_alignment_01/cell_alignment.tsv",
        "specimens": design / "specimen_decisions.tsv",
        "native_vector": diamond / "native_vector.tsv",
        "signals": diamond / "signal_replay.tsv",
        "supplies": diamond / "native_supply.tsv",
        "parameters": diamond / "fitted_point.tsv",
        "baseline": profiles / "baseline_vector.tsv",
        "grid": profiles / "profile_grid.tsv",
        "envelope": profiles / "lam_max_supply_envelope.tsv",
    }.items():
        copyfile(receipt(source), output / (name + ".tsv"))
    snap = read(receipt(figure_source / "cloneid_passaging_sum159_snapshot_20260731.tsv"))
    children = defaultdict(list)
    for row in snap:
        for parent in {row["passaged_from_id1"], row["passaged_from_id2"]} - {""}:
            children[parent].append(row)
    obs = read(receipt(figure_source / "invitro_observed_flow.tsv"))
    import csv

    with receipt(grid_path).open() as stream:
        prod = {(r["sample_name"], int(r["grid_index"])): r for r in csv.DictReader(stream)}
    book = load_workbook(receipt(checklist), read_only=True, data_only=True)
    mask = {
        r["event"]: r for r in read(output / "events.tsv") if r["modality"] == "corrected_count"
    }
    bundles = []
    curves = []
    for sample, passage, event, stamp, linked, downstream, *_ in book.active.iter_rows(
        min_row=7, max_row=26, values_only=True
    ):
        last = max(
            (r for r in children[passage] if r["event"] == "harvest"), key=lambda r: r["date"]
        )
        assert event == last["id"] and last["date"] == str(stamp) == mask[event]["timestamp"]
        donors = [r["id"] for r in children[event] if r["event"] == "seeding"]
        assert donors == ([downstream] if linked == "Yes" else [])
        bundles.append(
            dict(
                sample=sample,
                passage=passage,
                event=event,
                harvest_time=stamp,
                downstream=downstream or "",
                series="linked" if donors else "additional",
            )
        )
        hits = sorted(
            (r for r in obs if r["passage_id"] == passage), key=lambda r: int(r["grid_index"])
        )
        assert len(hits) == 200
        for i, row in enumerate(hits, 1):
            p = prod[sample, i]
            assert int(row["grid_index"]) == i and row["sample_name"] == sample.removeprefix(
                "Sample_"
            ).replace("SUM159", "SUM-159_NLS", 1)
            assert float(row["ploidy"]) == float(p["ploidy"]) and float(
                row["observed_log_density"]
            ) == float(p["log_density"])
            curves.append(
                dict(sample=sample, bin=i, ploidy=p["ploidy"], log_density=p["log_density"])
            )
    book.close()
    assert Counter(r["series"] for r in bundles) == {"linked": 16, "additional": 4}
    assert len({r["event"] for r in bundles}) == 20 and len(prod) == len(curves) == 4000
    write(output / "flow.tsv", bundles)
    write(output / "curves.tsv", curves)
    starts = []
    names = [r["parameter"] for r in read(output / "parameters.tsv")]
    paths = [
        profiles / "baseline/attempts.tsv",
        *sorted((profiles / "profiles").glob("*/attempts.tsv")),
    ]
    for p in paths:
        for r in read(receipt(p)):
            if (
                r.get("loss")
                and all(r.get(n) for n in names)
                and float(r.get("minimum_margin") or -1) >= 0
            ):
                starts.append(
                    {k: r[k] for k in ["attempt", "parameter", "value", "loss", "outcome", *names]}
                )
    write(output / "starts.tsv", starts)
    write(output / "sources.tsv", receipts)
    write(
        output / "checksums.tsv",
        [
            dict(file=p.name, sha256=digest(p))
            for p in sorted(output.glob("*.tsv"))
            if p.name != "checksums.tsv"
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("archive", "figure_source", "grid", "output"):
        parser.add_argument(name, type=Path)
    a = parser.parse_args()
    freeze(a.archive, a.figure_source, a.grid, a.output)

"""Assemble two fixed-reference lanes within each verified analysis environment."""

import argparse
from pathlib import Path

from records import read, write


def lane(row, reference):
    return dict(parameter=row["parameter"], side=row["side"], reference=reference,
                **{k: row[k] for k in ("center", "inside", "outside", "limit", "readouts",
                                       "observation_day_switches", "propagation_day_switches",
                                       "refinement_priority")})


def assemble(study, native, within_v7, arm):
    directions = read(native / "directional_ranges.tsv")
    if arm == "v7":
        receipt, = read(within_v7 / "scan/scan_receipt.tsv")
        assert receipt["status"] == "Complete" and receipt["directions"] == "28"
        assert receipt["passed_endpoint_replays"] == receipt["endpoint_replays"]
        existing = {(r["parameter"], r["side"]): r for r in directions if r["environment"] == "v7"}
        orange = []
        for r in read(within_v7 / "direction_comparison.tsv"):
            key = r["parameter"], r["side"]
            saved = existing[key]
            for field in ("center", "inside", "outside", "limit"):
                assert r[f"v7_{field}"] == saved[field], (key, field)
            assert r["v7_readout"] == saved["readouts"]
            fields = {k: r[f"seed144_{k}"] for k in ("center", "inside", "outside", "limit")}
            orange.append(dict(parameter=key[0], side=key[1], reference="seed144", **fields,
                               readouts=r["seed144_readout"], observation_day_switches="",
                               propagation_day_switches="", refinement_priority=""))
        blue = [lane(r, "refit") for r in existing.values()]
    else:
        receipt, = read(study / "scan_verified.tsv")
        assert receipt["status"] == "Passed" and receipt["directions"] == "28"
        blue = [lane(r, "refit") for r in read(study / "native_refit_directions.tsv")]
        orange = [lane(r, "seed144") for r in directions if r["environment"] == "seed144"]
    assert len(blue) == len(orange) == 28
    keys = [{(r["parameter"], r["side"]) for r in group} for group in (blue, orange)]
    assert keys[0] == keys[1] and len(keys[0]) == 28
    write(study / f"{arm}_within_environment_ranges.tsv", blue + orange)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path)
    parser.add_argument("native", type=Path)
    parser.add_argument("within_v7", type=Path)
    parser.add_argument("arm", choices=("v7", "native"))
    assemble(**vars(parser.parse_args()))

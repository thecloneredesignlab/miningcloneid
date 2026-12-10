"""Fixed-parameter scoring and predictions at the original V7 joint optimum."""

import argparse
import csv
import gzip
from pathlib import Path

import numpy as np

from audit import independent
from prediction_sensitivity import Forward, fixed_vector, observations, sample_manifest, verified_baseline
from records import digest, read, write
from support_bootstrap import load_vector, open_culture


CAPS = {"preflight": 20, "scan": 700, "refine": 465, "replay": 140}
COMPONENTS = ("count", "death", "kary", "flow")
PREDICTION_COLUMNS = ("point_id", "readout", "sample", "bin", "prediction", "reference", "delta")


class MeteredModel:
    def __init__(self, model, stream):
        self.model = model
        self.ledger = csv.writer(stream, delimiter="\t", lineterminator="\n")
        self.stream = stream
        self.point_id = "Base"
        self.last_details = None
        self.ledger.writerow(("point_id", "kind"))

    def __getattr__(self, name):
        return getattr(self.model, name)

    def record(self, kind):
        self.ledger.writerow((self.point_id, kind))
        self.stream.flush()

    def supply(self, *args):
        self.record("v7_supply")
        return self.model.supply(*args)

    def evaluate(self, *args):
        self.record("v7_score")
        result = self.model.evaluate(*args)
        self.last_details = result[1]
        return result


def prediction_values(model, labeled, values):
    for kind in ("count", "death"):
        for sample, value in zip(labeled[kind], values[kind]):
            yield (kind, sample, ""), float(value)
    for kind, bins in (("karyotype", np.arange(22, 155)), ("flow", model.grid)):
        for sample, distribution in zip(labeled[kind], values[kind]):
            for value, mass in zip(bins, distribution):
                yield (kind, sample, str(value)), float(mass)
            if kind == "karyotype":
                yield ("mean_ploidy", sample, ""), float(distribution @ bins / 22)


def write_prediction(writer, point_id, prediction, base):
    if prediction.keys() != base.keys():
        raise ValueError("V7 prediction keys differ from the reference")
    writer.writerows((point_id, *key, prediction[key], value, prediction[key] - value)
                     for key, value in base.items())


def read_prediction(file):
    with gzip.open(file, "rt") as stream:
        return {(r["readout"], r["sample"], r["bin"]): float(r["prediction"])
                for r in csv.DictReader(stream, delimiter="\t")}


def run(source, bootstrap, refined, phase, output, plan, preflight):
    output.mkdir(exist_ok=False, parents=True)
    model = open_culture(source)
    baseline_path = source / "F16_w1/baseline/best.tsv"
    archive, = read(refined / "run_receipt.tsv")
    if digest(baseline_path) != archive["baseline_sha256"]:
        raise ValueError("The joint estimate differs from the archived V7 prediction scan")
    if any(digest(source / "inputs" / row["file"]) != row["sha256"]
           for row in read(source / "inputs/checksums.tsv")):
        raise ValueError("A V7 input differs from its archived hash")
    base = load_vector(model, baseline_path)
    natural, _ = model.par.unpack(base)
    labels, manifest = sample_manifest(model)
    if manifest != read(refined / "sample_index.tsv"):
        raise ValueError("The V7 sample manifest differs from the archived scan")
    write(output / "samples.tsv", manifest)
    write(output / "parameter_registry.tsv", [
        dict(parameter=name, center=natural[model.par.slots[i]], lower=model.par.lo[i], upper=model.par.hi[i],
             transform="log1p" if model.par.zero[i] else "log" if model.par.log[i] else "linear",
             scale=model.par.scale[i])
        for i, name in enumerate(model.par.names[:14])
    ])
    write(output / "reference_vector.tsv", [
        dict(parameter=name, value=natural[slot]) for name, slot in zip(model.par.names, model.par.slots)
    ])
    raw, = read(baseline_path)
    write(output / "reference_score.tsv", [
        dict(total=raw["loss"], count=raw["count"], death=raw["death"], karyotype=raw["kary"], flow=raw["flow"])
    ])
    points = []
    with (output / "call_ledger.tsv").open("w") as log, gzip.open(output / "predictions.tsv.gz", "wt") as predictions:
        metered = MeteredModel(model, log)
        forward = Forward(metered, CAPS[phase])
        writer = csv.writer(predictions, delimiter="\t", lineterminator="\n")
        writer.writerow(PREDICTION_COLUMNS)
        if phase == "preflight":
            center, checks, flow_hash = verified_baseline(forward, source, bootstrap, base)
            details = metered.last_details
            write(output / "validation.tsv", checks)
            if flow_hash != archive["measured_flow_sha256"] or not all(r["passed"] for r in checks):
                raise ValueError("The V7 score and prediction replay did not pass")
            values = dict(prediction_values(model, labels, center))
            write_prediction(writer, "Base", values, values)
            points.append(score_row("Base", "", "", "Verified", details, "", ""))
        else:
            receipt, = read(preflight / "receipt.tsv")
            if receipt["status"] != "Complete" or receipt["phase"] != "preflight":
                raise ValueError("The V7 baseline gate did not pass")
            reference = read_prediction(preflight / "predictions.tsv.gz")
            grid = read(plan)
            assert grid and len(grid) <= CAPS[phase] // 2
            assert len({p["point_id"] for p in grid}) == len(grid)
            for row in grid:
                name = row["parameter"]
                i = model.par.indices[name]
                value = float(row["value"])
                if not model.par.lo[i] <= value <= model.par.hi[i] or value == natural[model.par.slots[i]]:
                    raise ValueError(f"Invalid perturbation for {name}")
                values = natural[model.par.slots].copy()
                values[i] = value
                coord = model.par.normal(values)[i]
                point, used = fixed_vector(model, base, i, coord)
                if not np.isclose(used, value, rtol=4e-15, atol=0):
                    raise ValueError(f"The native mapped value differs for {name}")
                metered.point_id = row["point_id"]
                status, margin, details = forward.evaluate(point)
                constraint = f"S{forward.supply_index + 1:03d}" if forward.supply_index is not None else ""
                if status == "Verified":
                    prediction = dict(prediction_values(model, labels, observations(model, details)))
                    if phase == "replay":
                        scores = independent(model, point, 16, 1, details)
                        assert max(abs(v - details["parts"][k]) for k, v in scores.items()) <= 1e-6
                    write_prediction(writer, row["point_id"], prediction, reference)
                points.append(score_row(row["point_id"], name, value, status, details, margin, constraint))
    write(output / "scores.tsv", points)
    write(output / "receipt.tsv", [dict(phase=phase, status="Complete", points=len(points),
                                       calls=sum(forward.calls.values()))])


def score_row(point_id, name, value, status, details, margin, constraint):
    parts = details["parts"] if details is not None else {}
    return dict(point_id=point_id, parameter=name, value=value, status=status,
                total=sum(parts[k] for k in COMPONENTS) if parts else "",
                growth="", count=parts.get("count", ""), death=parts.get("death", ""),
                karyotype=parts.get("kary", ""), flow=parts.get("flow", ""), count_scale=parts.get("sigma", ""),
                donor_margin=margin, limiting_constraint=constraint,
                changed_observation_days="", changed_propagation_days="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "bootstrap", "refined"):
        parser.add_argument(name, type=Path)
    parser.add_argument("phase", choices=CAPS)
    for name in ("output", "plan", "preflight"):
        parser.add_argument(name, type=Path)
    run(**vars(parser.parse_args()))

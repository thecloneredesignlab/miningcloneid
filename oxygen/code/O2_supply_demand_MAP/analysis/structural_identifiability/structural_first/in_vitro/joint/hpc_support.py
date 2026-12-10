"""Verify a transferred V7 checkpoint and resume it on a Slurm node."""

import argparse
import platform
import signal
from hashlib import sha256
from pathlib import Path

import numpy as np
import scipy

from fit import saved
from records import digest, read, write
from support_bootstrap import (
    NEST,
    bound,
    draw,
    exact_score,
    generator,
    load_vector,
    open_culture,
    qualified,
)
from support_endpoints import advance


def check_checkpoint(source, run, batch, output):
    """Replay the observed baseline and one saved verified pair per anchor."""
    if (np.__version__, scipy.__version__) != ("2.2.6", "1.15.3"):
        raise RuntimeError("V7 requires the frozen NumPy and SciPy versions")
    for row in read(run / "input_receipt.tsv"):
        relative = row["source"]
        if relative != "build/culture.dylib" and digest(source / relative) != row["sha256"]:
            raise ValueError(f"Frozen input checksum mismatch: {relative}")

    model = open_culture(source)
    baseline_file = source / "F16_w1/baseline/best.tsv"
    base = load_vector(model, baseline_file)
    baseline, error, _ = exact_score(model, base)
    baseline_difference = abs(baseline - float(read(baseline_file)[0]["loss"]))
    if baseline_difference > 1e-6 or min(model.supply(base)[0]) < 0:
        raise ArithmeticError("Observed four-readout baseline did not reproduce")

    folder = run / "batches" / f"batch_{batch:03d}"
    if read(folder / "complete.tsv") != [{"batch": str(batch), "status": "complete"}]:
        raise ValueError("The handoff batch is not sealed")
    checks = []
    flow_hash = sha256(model.mass.tobytes()).hexdigest()
    for entry in read(folder / "anchor_manifest.tsv"):
        anchor = run / "anchors" / entry["anchor"]
        if (anchor / "observed_failure.tsv").exists():
            continue
        design = read(anchor / "design.tsv")[0]
        for label in ("generator", "seed"):
            filename = "generator.tsv" if label == "generator" else "seeds.tsv"
            if digest(anchor / filename) != design[f"{label}_hash"]:
                raise ValueError(f"Checkpoint checksum mismatch: {anchor.name}/{filename}")
        if flow_hash != design["flow_hash"]:
            raise ValueError("The fixed flow observations do not match the checkpoint")
        x = load_vector(model, anchor / "generator.tsv")
        null, _, _ = exact_score(model, x)
        if abs(null - float(design["observed_restricted"])) > 1e-6:
            raise ArithmeticError(f"Observed restricted fit did not reproduce: {anchor.name}")
        verified = [
            (p.parent, record)
            for p in sorted(anchor.glob("draws/*/pair.tsv"))
            for record in read(p)
            if record["status"] == "verified"
        ]
        if not verified:
            continue
        sample, record = verified[0]
        archived = sample / "observations.tsv"
        if digest(archived) != record["dataset_hash"] or record["flow_hash"] != flow_hash:
            raise ValueError(f"Saved pair checksum mismatch: {sample}")

        seed = read(anchor / "seeds.tsv")[int(record["replicate"]) - 1]
        generated = draw(model, generator(model, x), seed["entropy"])
        observations = read(archived)
        counts = np.array([float(r["value"]) for r in observations if r["readout"] == "log_count"])
        dead = np.array([float(r["value"]) for r in observations if r["readout"] == "dead"])
        kary = np.array([float(r["value"]) for r in observations if r["readout"] == "karyotype"])
        kary = kary.reshape(model.kary.shape)
        count_difference = float(np.max(np.abs(counts - generated[0])))
        if (
            count_difference > 1e-9
            or not np.array_equal(dead, generated[1])
            or not np.array_equal(kary, generated[2])
        ):
            raise ArithmeticError(f"Frozen seed did not reproduce saved observations: {sample}")
        # Replay the transferred observations without relying on a regenerated count rounding.
        with bound(model, (counts, dead, kary)):
            scores = []
            for arm in ("restricted", "unrestricted"):
                best, passed = qualified(model, read(sample / f"{arm}.tsv"))
                if not passed:
                    raise ArithmeticError(f"Archived {arm} did not meet the pair gate: {sample}")
                score, _, _ = exact_score(model, saved(model, best))
                if abs(score - float(best["loss"])) > 1e-6:
                    raise ArithmeticError(f"Archived {arm} score did not reproduce: {sample}")
                scores.append(score)
        statistic = max(0.0, scores[0] - scores[1])
        if scores[0] < scores[1] - NEST or abs(statistic - float(record["statistic"])) > 1e-6:
            raise ArithmeticError(f"Saved pair statistic did not reproduce: {sample}")
        checks.append(
            dict(
                anchor=anchor.name,
                replicate=record["replicate"],
                count_difference=count_difference,
                statistic_difference=abs(statistic - float(record["statistic"])),
                baseline_difference=baseline_difference,
                independent_baseline_error=error,
                flow_sha256=flow_hash,
                native_library_sha256=digest(source / "build/culture.dylib"),
                platform=platform.machine(),
                python=platform.python_version(),
                numpy=np.__version__,
                scipy=scipy.__version__,
            )
        )
    if not checks:
        raise RuntimeError("No verified saved pairs were available for replay")
    write(output, checks)
    print(f"Checkpoint verification passed for {len(checks)} anchors", flush=True)


def resume(source, run, html):
    class CheckpointRequested(Exception):
        pass

    def request_checkpoint(_signal, _frame):
        raise CheckpointRequested

    signal.signal(signal.SIGUSR1, request_checkpoint)
    try:
        advance(source, run, html)
    except CheckpointRequested:
        print("Slurm requested a checkpoint; saved pair results are retained", flush=True)
        return 75
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("run", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--check-batch", type=int)
    args = parser.parse_args()
    source, run, output = (p.resolve() for p in (args.source, args.run, args.output))
    if args.check_batch is not None:
        check_checkpoint(source, run, args.check_batch, output)
    else:
        raise SystemExit(resume(source, run, output))

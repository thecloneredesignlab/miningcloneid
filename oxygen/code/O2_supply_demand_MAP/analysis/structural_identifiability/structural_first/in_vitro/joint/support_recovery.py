"""Recheck a missed first-wave gate on the same frozen draws with saved endpoints."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from shutil import copyfile
from time import process_time

import numpy as np

from records import digest, read, write
from fit import fit
from support_bootstrap import (
    NEST, archive_draw, bound, choose_start, draw, exact_score, generator, load_vector,
    mapping, open_culture, qualified, saved,
)


def recover_case(request):
    source, anchor, folder = request
    tag = folder / "pair_before_recovery.tsv"
    if tag.exists():
        return
    run_at = process_time()
    model = open_culture(source)
    spec, = read(anchor / "design.tsv")
    original, = read(folder / "pair.tsv")
    assert original["status"] == "unresolved"
    x = load_vector(model, anchor / "generator.tsv")
    fix = mapping(model, spec["parameter"], float(spec["coordinate"]), x)
    seed = read(anchor / "seeds.tsv")[int(folder.name) - 1]
    draws = draw(model, generator(model, x), seed["entropy"])
    assert archive_draw(model, draws, folder) == original["dataset_hash"]
    scale = np.array([float(r["scale"]) for r in read(anchor / "solver_scaling.tsv")])
    banks = {arm: read(folder / (arm + ".tsv")) for arm in ("restricted", "unrestricted")}
    recovered = {}
    with bound(model, draws):
        for arm, bank in banks.items():
            good, reproduced = qualified(model, bank)
            path = folder / (arm + "_recovery.tsv")
            extra = read(path) if path.exists() else []
            if not reproduced and not extra:
                candidates = sorted(
                    (r for r in bank if float(r["margin"]) >= 0),
                    key=lambda r: float(r["loss"]),
                )
                fixed = fix if arm == "restricted" else {}
                x0 = choose_start(model, [saved(model, r) for r in candidates], fixed, bank)
                if x0 is not None:
                    extra = [fit(model, x0, 16, 1, fixed, "Same-draw recovery from the floor",
                                 coordinate_scales=scale, max_iterations=220)]
                    write(path, extra)
            recovered[arm] = [*bank,*extra]
        rr, r_ok = qualified(model,recovered["restricted"])
        uu, u_ok = qualified(model,recovered["unrestricted"])
        if rr is not None and uu is not None:
            r_score, er, _ = exact_score(model,saved(model,rr))
            u_score, eu, _ = exact_score(model,saved(model,uu))
            assert all(saved(model,rr)[j] == v for j, v in fix.items())
            signed = r_score - u_score
            floor = {arm:min(float(t["loss"]) for t in bank if float(t["margin"])>=0)
                     for arm,bank in recovered.items()}
            fd = floor["restricted"] - floor["unrestricted"]
            err = max(er,eu,abs(r_score-float(rr["loss"])),abs(u_score-float(uu["loss"])))
            nested = min(signed,fd) >= -NEST and err < 1e-6
            valid = r_ok and u_ok and nested
        else:
            valid = nested = False
            signed = fd = err = ""
    assert sha256(model.mass.tobytes()).hexdigest() == original["flow_hash"]
    original.update(status="verified" if valid else "unresolved",
                    statistic=max(0,signed) if valid else "", signed=signed, floor_delta=fd,
                    restricted_reproduced=r_ok,unrestricted_reproduced=u_ok,
                    replay_error=err,nested=nested,
                    recovery_optimizations=sum(len(recovered[a])-len(banks[a]) for a in banks),
                    cpu_seconds=float(original["cpu_seconds"])+process_time()-run_at)
    copyfile(folder/"pair.tsv", tag)
    write(folder/"pair.tsv", [original])
    return folder.name, original["status"]


def recover_gate(source, anchors, gate):
    requests=[]
    for a, row in zip(anchors,gate):
        if int(row["processed"])!=25 or int(row["verified"])>=23:
            continue
        for folder in sorted(a.glob("draws/*")):
            path=folder/"pair.tsv"
            if int(folder.name)<=25 and path.exists() and read(path)[0]["status"]=="unresolved":
                requests.append((source,a,folder))
    if not requests:
        return False
    with ProcessPoolExecutor(max_workers=4) as pool:
        for outcome in pool.map(recover_case,requests):
            if outcome:
                print("Same-draw first-wave recovery", *outcome,flush=True)
    return True

"""Certify rank in pre-floor Gaussian flow coordinates at two registered witnesses."""

from pathlib import Path
import argparse
from shutil import copyfile
from flint import ctx, arb_mat
from interval_passages import propagate, qr_take, precondition
from interval_operator import encode, decode
from records import read, write, digest


def freeze(archive, run):
    source = archive / "20261122_in_vitro_joint_structural_steps04_07_01"
    folder = run / "structural_inputs"
    folder.mkdir(exist_ok=True)
    rows = []
    for name, src in [
        ("original", source / "free_384/witness.tsv"),
        ("second", source / "free_512_second/witness.tsv"),
        ("cases", source / "case_results.tsv"),
        ("verification", source / "certificate_verification.tsv"),
    ]:
        copyfile(src, folder / (name + ".tsv"))
        rows.append(dict(file=name + ".tsv", source=str(src.resolve()), sha256=digest(src)))
    write(folder / "checksums.tsv", rows)


def certify(run, name):
    ctx.prec = 512
    folder = run / "structure" / name
    folder.mkdir(exist_ok=True, parents=True)
    d = run / "structural_inputs"
    for r in read(d / "checksums.tsv"):
        assert digest(d / r["file"]) == r["sha256"]
    raw = {r["parameter"]: r["value"] for r in read(d / (name + ".tsv"))}
    blocks, checks, _, _ = propagate("free", name, design_dir=run / "inputs", parameter_values=raw)
    ((cols, jac),) = blocks.values()
    write(folder / "branches.tsv", checks)
    count = next(k[1] for k in jac if k[0] == "F" and "_C_A1_" in k[1])
    first = [k for k in jac if k[0] == "F" and k[1] == count]
    rest = [k for k in jac if k not in first]
    A = arb_mat([jac[k][18:] for k in first])
    B = arb_mat([jac[k][:18] for k in first])
    inv, e = precondition(A)
    assert inv is not None and e < 1
    Schur = arb_mat([jac[k][:18] for k in rest]) - arb_mat([jac[k][18:] for k in rest]) * A.solve(B)
    chosen = qr_take(Schur.tolist(), 18)
    keys = first + [rest[i] for i in chosen]
    mat = arb_mat([jac[k] for k in keys])
    inv, err = precondition(mat)
    assert inv is not None and err < 1, (name, str(err))
    write(
        folder / "minor.tsv",
        (
            dict(
                row=i,
                column=j,
                label="|".join(map(str, keys[i])),
                parameter=cols[j],
                **encode(mat[i, j]),
            )
            for i in range(150)
            for j in range(150)
        ),
    )
    verify(run, name)
    write(
        folder / "rank.tsv",
        [
            dict(
                witness=name,
                root=checks[0]["root"],
                rows=150,
                columns=150,
                composition=132,
                observation=4,
                mechanisms=14,
                first_flow=count,
                composition_inverse_residual=str(e),
                full_inverse_residual=str(err),
                source="C+D+linked flow; other root columns are identically zero",
            )
        ],
    )
    print(name, "certificate verified", flush=True)


def verify(run, name):
    folder = run / "structure" / name
    rows = read(folder / "minor.tsv")
    assert len(rows) == 150**2
    mat = arb_mat(150, 150)
    for r in rows:
        mat[int(r["row"]), int(r["column"])] = decode(r)
    _, err = precondition(mat)
    assert err < 1
    determinant = mat.det()
    assert determinant.is_finite() and not determinant.contains(0)
    write(
        folder / "verification.tsv",
        [
            dict(
                check="Independent round trip of full 150-column dyadic interval minor",
                sha256=digest(folder / "minor.tsv"),
                bound=str(err),
                determinant=str(determinant),
                excludes_zero=True,
                passed=True,
            )
        ],
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run", type=Path)
    ap.add_argument("stage", choices=["freeze", "original", "second", "verify"])
    ap.add_argument("--archive", type=Path)
    a = ap.parse_args()
    if a.stage == "freeze":
        freeze(a.archive, a.run)
    elif a.stage == "verify":
        ctx.prec = 512
        for name in ("original", "second"):
            verify(a.run, name)
    else:
        certify(a.run, a.stage)

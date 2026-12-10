"""Rebuild in temporary storage and deny Python access to any original project path."""

import argparse
from pathlib import Path
import os
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from records import write


def parent(run, forbidden):
    src = Path(__file__).resolve().parent
    with TemporaryDirectory() as tmp:
        isolated = Path(tmp)
        code = isolated / "joint"
        shutil.copytree(src, code, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
        folder = isolated / "data"
        folder.mkdir()
        for sub in ["inputs", "structural_inputs", "structure"]:
            shutil.copytree(run / sub, folder / sub)
        subprocess.run(["sh", str(code / "run.sh"), "build", str(folder)], cwd=isolated, check=True)
        env = dict(
            os.environ,
            PYTHONDONTWRITEBYTECODE="1",
            OPENBLAS_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
            VECLIB_MAXIMUM_THREADS="1",
        )
        subprocess.run(
            [
                sys.executable,
                "-B",
                str(code / "isolated_test.py"),
                str(folder),
                "--child",
                "--forbid",
                str(forbidden),
            ],
            cwd=isolated,
            check=True,
            env=env,
        )
        shutil.copyfile(folder / "validation.tsv", run / "isolated_validation.tsv")
        shutil.copyfile(folder / "isolation.tsv", run / "isolation.tsv")


def child(run, forbidden):
    def block(event, args):
        if event in ("open", "ctypes.dlopen") and args and isinstance(args[0], (str, bytes)):
            path = Path(os.fsdecode(args[0])).resolve()
            if path.is_relative_to(forbidden):
                raise PermissionError("External checkout access: " + str(path))

    sys.addaudithook(block)
    from validate import validate
    from structure import verify
    from flint import ctx
    from fit import selected
    from audit import independent
    from report import classify

    validate(run)
    ctx.prec = 512
    for w in ("original", "second"):
        verify(run, w)
    p = Path(__file__).resolve().parent
    for mod in (
        "model",
        "records",
        "fit",
        "audit",
        "structure",
        "interval_operator",
        "interval_passages",
        "report",
        "plot_calendar",
    ):
        assert Path(sys.modules[mod].__file__).resolve().parent == p
    write(
        run / "isolation.tsv",
        [
            dict(check="Standalone native rebuild and numerical gate", passed=True),
            dict(check="Two sealed interval minors reverified independently", passed=True),
            dict(check="All project imports resolved inside isolated joint copy", passed=True),
            dict(
                check="Original project checkout denied by audit hook during numerical tests",
                passed=True,
            ),
        ],
    )


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("run", type=Path)
    a.add_argument("--forbid", type=Path, required=True)
    a.add_argument("--child", action="store_true")
    args = a.parse_args()
    (child if args.child else parent)(args.run.resolve(), args.forbid.resolve())

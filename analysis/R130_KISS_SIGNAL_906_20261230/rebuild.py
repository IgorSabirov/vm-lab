#!/usr/bin/env python3
"""Rebuild one 906 package from source, without any stored computation outputs.

Run from the publication directory, e.g.
  python3 -B rebuild.py Signal_906 --out /tmp/recovered/Signal_906
Only the verified files from runs/comparison.csv are exported. The input
tree can be complete or lack all those files, including their directories.
Python 3.12 and g++ with C++17 on Linux suffice. No downloads or shell calls.
"""
import argparse
import csv
import gzip
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

COUNTS = {"Kiss_906": 23, "Model_906": 43, "Rhythm_906": 20, "Signal_906": 22}
# These are frozen inputs, not the outputs listed in runs/comparison.csv.
EXTRA = {
    "Kiss_906": ("anchors.json",),
    "Model_906": ("base.html",),
    "Rhythm_906": (),
    "Signal_906": ("growth/reference.csv", "reference/certificates.csv",
                   "reference/extended.csv", "reference/threshold.csv", "reference/widths.csv"),
}
# Groups are independent. Tasks within each group must run in order.
# Tuple entries capture stdout, optionally supplying the third entry as stdin.
GROUPS = {
    "Kiss_906": [
        [("source/Hybrid_906.py", "runs/original.log")],
        ["classic/experiment.py", "identity/identity.py", "loop/verify_loop.py"],
        ["certify.py", "contact.py", "generate.py"],
    ],
    "Model_906": [
        [("longer.cpp", "data/longer.csv")],
        ["blocks/check.py"],
        [("blocks/search.cpp", "blocks/reentry.csv")],
        ["laws/lcheck.py", "laws/blind.py"],
        ["growth/growth.py"],
        [("snapshot.cpp", "data/snapshots.csv"), "memory.py",
         ("background.cpp", "data/background.csv", "data/readout.csv"), "echo.py", "routes.py"],
        [("extend/verify.cpp", "extend/extend.csv")],
        [("rulecontrol/control.cpp", "rulecontrol/control.csv"), "rulecontrol/check.py",
         ("rulecontrol/window.cpp", "rulecontrol/window.csv")],
    ],
    "Rhythm_906": [
        ["transfer/run.py"], [("unprepared.cpp", "data/relax.csv")],
        ["periods/test.py"], ["sector.py"], ["local/detector.py"], ["lengths.py"],
    ],
    "Signal_906": [
        ["scan/run.py"], [("sparse.cpp", "data/sparse.csv")], ["basic.py"],
        ["growth/proof.py"], ["local/cone.py"],
    ],
}
FINAL = {
    "Kiss_906": [],
    "Model_906": ["validate.py", "render.py"],
    "Rhythm_906": ["verify.py"],
    "Signal_906": ["audit.py", "legacy.py"],
}


def digest(path, unpack=False):
    with (gzip.open(path, "rb") if unpack else path.open("rb")) as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def expected_files(src):
    with (src / "runs/comparison.csv").open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    expected = {}
    for row in rows:
        path = Path(row["file"])
        if path.is_absolute() or ".." in path.parts or not path.name or path in expected:
            raise ValueError(f"Invalid or duplicate output path: {path}")
        expected[path] = row["expected_sha256"]
    if len(expected) != COUNTS[src.name]:
        raise ValueError(f"{src.name}: expected {COUNTS[src.name]} output entries, got {len(expected)}")
    return expected


def stage(src, work, expected):
    # Recreate empty directories that Git cannot store. Never copy a result,
    # even from a locally complete checkout.
    required = {Path(name) for name in EXTRA[src.name]}
    required.update(p.relative_to(src) for ext in ("*.py", "*.cpp") for p in src.rglob(ext))
    for rel in sorted(required):
        if rel in expected:
            raise ValueError(f"Output in input set: {rel}")
        target = work / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src / rel, target)
    for rel in expected:
        (work / rel).parent.mkdir(parents=True, exist_ok=True)


def calculate(package, work, jobs):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONHASHSEED="0",
               PYTHONUTF8="1", LC_ALL="C.UTF-8")
    env.pop("PYTHONOPTIMIZE", None)
    env.pop("PYTHONPATH", None)

    def group(items):
        for entry in items:
            name, *redirections = [entry] if isinstance(entry, str) else entry
            print(f"[{package}] {name}", flush=True)
            if name.endswith(".cpp"):
                binary = work / (Path(name).stem + ".bin")
                subprocess.run(["g++", "-std=c++17", "-O3", name, "-o", binary],
                               cwd=work, env=env, check=True)
                command = [binary]
            else:
                command = [sys.executable, "-B", name]
            stdin = (work / redirections[1]).read_bytes() if len(redirections) > 1 else None
            if redirections:
                with (work / redirections[0]).open("xb") as out:
                    subprocess.run(command, cwd=work, env=env, check=True, input=stdin, stdout=out)
            else:
                subprocess.run(command, cwd=work, env=env, check=True)

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(group, GROUPS[package]))
    group(FINAL[package])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("package", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=min(os.cpu_count() or 1, 4))
    args = parser.parse_args()
    src, out = args.package.resolve(), args.out.resolve()
    if src.name not in COUNTS or not src.is_dir():
        parser.error("Provide a package directory named " + ", ".join(COUNTS))
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    if out == src or src in out.parents or (out.exists() and (not out.is_dir() or any(out.iterdir()))):
        parser.error("--out must be a new or empty directory outside the input package")
    expected = expected_files(src)
    with tempfile.TemporaryDirectory(prefix=src.name + "_") as temp:
        work = Path(temp)
        stage(src, work, expected)
        calculate(src.name, work, args.jobs)
        failures = []
        for rel, sha in expected.items():
            path = work / rel
            actual = digest(path) if path.is_file() else "missing"
            if actual != sha:
                failures.append(f"{rel}: expected {sha}, got {actual}")
            if rel.suffix == ".gz" and path.is_file():
                print(f"[{src.name}] uncompressed SHA-256 {rel}: {digest(path, True)}")
        if failures:
            raise SystemExit("Reproduction failed\n" + "\n".join(failures))
        for rel in expected:
            destination = out / rel
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(work / rel, destination)
    print(f"[{src.name}] {len(expected)} files verified and exported to {out}")


if __name__ == "__main__":
    main()

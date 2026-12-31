#!/usr/bin/env python3
"""Regenerate the omitted base NPZ files in an unpacked Druse_Relay_906 tree.

The original SHA256SUMS supplies names and reference hashes, not trajectory data.
Uses a disposable scratch tree so that auxiliary writes to CSV cannot replace
the published observations. On a different processor inspect the hash report
before drawing conclusions. --strict requires byte-for-byte matches.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
if not __debug__:
    raise RuntimeError("Run without -O")

import numpy as np

PATTERNS = ("contact/state/*/*.npz", "renewal/orders.npz",
            "seam/patch/*.npz", "seam/frames/*.npz", "seam/final/*.npz",
            "seam/out/fresh5.npz", "cavity/out/*.npz", "ablate/out/*.npz")
SERIES = ("base", "large", "largeH")
MODULES = ("contact", "renewal", "seam", "ablate", "cavity")
SMOKE = {"contact": "0m_0_0.npz", "ablate": "whole_1_0.004.npz",
         "seam": "1_0.004.npz", "cavity": "flip.npz"}


def omitted(p):
    return any(Path(p).match(pat) for pat in PATTERNS)


def execute(directory, *args):
    print("run", directory.name, *args, flush=True)
    subprocess.run(args, cwd=directory, check=True)


def worker_start(root, module):
    os.chdir(Path(root) / module)
    sys.path.insert(0, os.getcwd())


def contact(p):
    from experiment import init, run
    from larger import big_init
    tag, b, j = p.stem.split("_")
    series = p.parent.name
    dt = .002 if series == "largeH" else .004
    x, v, m, _ = (init if series == "base" else big_init)(tag, int(b), int(j))
    X, V, th = run(x, v, dt=dt, save=25)
    F, U, post = run(X[-1, m:], V[-1, m:], dt=dt, blocks=25, warm=0, alpha=0., save=5)
    assert np.array_equal(X[-1, m:], F[0]) and F.shape == (6, 1450, 3)
    np.savez(p, x=X, v=V[-1], F=F, U=U[-1], th=th, post=post)


def ablate(p):
    # extra.act implements the same simulation for all seven masks. The four
    # standard masks and the three extra masks are fixed in out/masks.csv.
    from extra import act
    name, sign, dt = p.stem.split("_")
    act((name, int(sign), float(dt)))


def seam(p):
    from regrow import initial
    from patch_run import entry
    from md import run
    if p.parent.name == "patch":
        parts = p.stem.split("_")
        radius = float(parts[0]) if len(parts) == 3 else 3.70
        ids, x, v, g, w, seed = entry(radius)
    else:
        tag = p.stem.split("_")[0]
        _, x, v, g, w, seed = initial(Path("in") / (tag + ".npz"))
    sign, dt = p.stem.split("_")[-2:]
    X, V, th = run(np.vstack((int(sign)*x, g)), np.vstack((int(sign)*v, w)),
                   dt=float(dt), blocks=275, save=25, warm=250, alpha=.62, temp=.222)
    if p.parent.name == "patch":
        np.savez_compressed(p, X=X, th=th, ids=ids, seed=seed)
        if p.name == "8.10_-1_0.004.npz":
            np.savez_compressed("out/fresh5.npz", v=V[-1])
    else:
        np.savez_compressed(p, y=X[-1], th=th)
        np.savez_compressed(Path("frames") / p.name, X=X)


def rebuild(tmp, module, todo, workers):
    work = tmp / module
    if module == "renewal":
        execute(work, sys.executable, "measure.py")
        return
    if module == "cavity":
        names = {p.stem for p in todo}
        if "fatigue" in names:
            names.add("validation")
        if "validation" in names:
            names.add("two")
        for key in ["two", "witness", "refined", "split", "flip", "validation", "fatigue"]:
            if key in names:
                script = {"witness": "certify", "refined": "refine"}.get(key, key)
                execute(work, sys.executable, script + ".py")
        return
    jobs = set()
    for p in todo:
        if p.parent.name == "frames":
            p = Path("seam/final") / p.name
        if p.name == "fresh5.npz":
            p = Path("seam/patch/8.10_-1_0.004.npz")
        jobs.add(p.relative_to(module))
    with ProcessPoolExecutor(workers, initializer=worker_start, initargs=(tmp, module)) as pool:
        for i, _ in enumerate(pool.map(globals()[module], sorted(jobs)), start=1):
            if i % 8 == 0 or i == len(jobs):
                print(module, i, "/", len(jobs), flush=True)


def validate(p):
    with np.load(p, allow_pickle=False) as data:
        if not data.files:
            raise ValueError(f"Empty archive {p}")
        for key in data.files:
            a = data[key]
            if not np.isfinite(a).all():
                raise ValueError(f"Nonfinite {p} {key}")
        if p.parts[-4:-2] == ("contact", "state"):
            assert np.array_equal(data["x"][-1, -1450:], data["F"][0])
            assert data["F"].shape == (6, 1450, 3)
        if p.name == "orders.npz":
            assert len(data.files) == 2304
        if p.parent.name in ("patch", "frames"):
            assert data["X"].shape == (12, 1672, 3)
        if p.parent.name == "final":
            assert data["y"].shape == (1672, 3)
        if p.parts[-3:-1] == ("ablate", "out"):
            assert len(data["ids"]) == data["x"].shape[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path)
    parser.add_argument("--module", choices=(*MODULES, "all"), default="all")
    parser.add_argument("--series", nargs="+", choices=SERIES, default=SERIES)
    parser.add_argument("--workers", type=int, default=int(os.environ.get("WORKERS", "2")))
    parser.add_argument("--smoke", action="store_true", help="One NPZ per selected contact series, one per other module (orders.npz is indivisible)")
    parser.add_argument("--strict", action="store_true")
    parser.add_argument("--report", type=Path, help="Record reference and observed SHA256 in JSON")
    parser.add_argument("--list", action="store_true", help="Print all selected paths without running calculations")
    opts = parser.parse_args()
    base = opts.parent.resolve(strict=True)
    manifest = {}
    for line in (base / "SHA256SUMS").read_text().splitlines():
        sha, loc = line.split(maxsplit=1)
        p = Path(loc)
        if p.is_absolute() or ".." in p.parts or len(sha) != 64:
            raise ValueError(loc)
        manifest[p] = sha
    selected = [k for k in MODULES if opts.module in ("all", k)]
    paths = sorted(p for p in manifest if omitted(p) and p.parts[0] in selected
                   and (p.parts[0] != "contact" or p.parent.name in opts.series)
                   and (not opts.smoke or p.name == SMOKE.get(p.parts[0], "orders.npz")))
    if not paths:
        raise RuntimeError("No matching NPZ entries in SHA256SUMS")
    if opts.list:
        for p in paths:
            print(p)
        return
    missing = {p for p in paths if not (base / p).exists()}
    todo = {k: sorted(p for p in missing if p.parts[0] == k) for k in MODULES}
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        if missing:
            for p in manifest:
                if p.parts[0] not in MODULES or omitted(p):
                    continue
                (tmp / p).parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(base / p, tmp / p)
            for path in ["seam/patch", "seam/final", "seam/frames", "seam/out",
                         "ablate/out", "cavity/out", *["contact/state/" + s for s in SERIES]]:
                (tmp / path).mkdir(parents=True, exist_ok=True)
            if todo["contact"] or todo["ablate"]:
                execute(tmp, "sh", "contact/LJfast/build.sh")
            if todo["seam"] or todo["cavity"]:
                # seam and cavity used the scalar seam/replay.sh build. A
                # native AVX-512 build changes the reduction order of forces.
                execute(tmp / "seam", "g++", "-O3", "-std=c++17", "-fPIC", "-shared",
                        "-ffp-contract=off", "md.cpp", "-o", "lj_core.so")
            for mod in selected:
                if todo[mod]:
                    rebuild(tmp, mod, todo[mod], opts.workers)
                    for p in todo[mod]:
                        validate(tmp / p)
                        dest = base / p
                        dest.parent.mkdir(parents=True, exist_ok=True)
                        with dest.open("xb") as f, (tmp / p).open("rb") as src:
                            shutil.copyfileobj(src, f)
    result = []
    for p in paths:
        if p not in missing:
            validate(base / p)
        digest = hashlib.sha256((base / p).read_bytes()).hexdigest()
        result.append(dict(path=str(p), created=p in missing, sha256=digest,
                           reference=manifest[p], exact=digest == manifest[p]))
    exact = sum(r["exact"] for r in result)
    print(f"NPZ verified {len(paths)}, created {len(missing)}, identical SHA256 {exact}/{len(paths)}")
    if opts.report:
        opts.report.write_text(json.dumps(result, indent=2) + "\n")
    if exact < len(paths):
        print("Different hashes. Treat as a separate numerical run. First differences:",
              [r["path"] for r in result if not r["exact"]][:8], file=sys.stderr)
        if opts.strict:
            sys.exit(1)


if __name__ == "__main__":
    main()

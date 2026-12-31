#!/usr/bin/env python3
"""Восстановление state/ из кода и проверка S1 без перезаписи эталонов.

python3 s1.py Druse_Relay_906 Druse_Relay_906_S1 [--workers 4] [--strict]
Родитель содержит траектории large и largeH, созданные на одной машине.
По умолчанию требуются внутренние проверки, --strict требует также SHA-256.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor

for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True
import numpy as np


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def manifest(root):
    entries = {}
    for line in (root / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ", 1)
        if name in entries or Path(name).is_absolute() or ".." in Path(name).parts:
            raise ValueError(name)
        entries[name] = digest
    return entries


def read(path):
    with path.open(newline="") as src:
        return list(csv.DictReader(src))


def key(row):
    return "_".join(row[k] for k in ("root", "b", "j"))


def install(path, dest):
    """Проверка уже существующей части незавершённого опыта."""
    if dest.exists():
        if sha(path) != sha(dest):
            raise ValueError(f"Файл уже существует и отличается от пересчёта: {dest}")
    else:
        path.replace(dest)


def grow(job):
    from larger import run_large
    name, scratch, out = job
    tag, b, j = name.split("_")
    run_large((tag, int(b), int(j), .002, "S1"))
    for ext in (".npz", ".csv"):
        install(scratch / (name + ext), out / (name + ext))
    return name


def reverse(job):
    """Свободное движение после удаления родителя, как в pair.evaluate."""
    from experiment import run
    src, dt, dest, scratch = job
    with np.load(src, allow_pickle=False) as w:
        x = w["x"][-1, -1450:]
        v = w["v"][-1450:]
    frames, velocity, log = run(x, -v, dt=dt, blocks=25, warm=0, alpha=0., save=5)
    path = scratch / dest.name
    np.savez_compressed(path, F=frames, U=velocity[-1], post=log)
    install(path, dest)
    return dest.name


def run_jobs(worker, jobs, n):
    if not jobs:
        return
    with ProcessPoolExecutor(n) as pool:
        for i, name in enumerate(pool.map(worker, jobs), 1):
            if i % 8 == 0 or i == len(jobs):
                print(worker.__name__, i, "/", len(jobs), name, flush=True)


def check_free(w):
    f, p = w["F"], w["post"]
    assert f.shape == (6, 1450, 3) and p.shape == (25, 7)
    assert w["U"].shape == (1450, 3)
    assert np.isfinite(f).all() and np.isfinite(w["U"]).all() and np.isfinite(p).all()
    assert np.array_equal(p[:, 0], np.arange(1, 26)) and (p[:, 1] == 1.).all()
    assert np.array_equal(p[:, 5], p[:, 6]) and np.array_equal(p[1:, 4], p[:-1, 6])
    return f, p


def check_run(src, dest, series, name, parent, refs):
    from experiment import fit, largest, reg, measure
    with np.load(src, allow_pickle=False) as w, np.load(dest, allow_pickle=False) as minus:
        f, p = check_free(w)
        g, q = check_free(minus)
        x, th = w["x"], w["th"]
        m = len(x[0]) - 1450
        assert x.shape == (11, 1450+m, 3) and w["v"].shape == (1450+m, 3)
        assert np.isfinite(x).all() and np.isfinite(w["v"]).all()
        assert th.shape == (250, 7) and np.isfinite(th).all()
        assert np.array_equal(x[-1, m:], f[0]) and np.array_equal(f[0], g[0])
        assert abs(p[0, 4] - q[0, 4]) < 1e-8
        if series != "large" and parent is not None:
            with np.load(parent / "large" / src.name) as base:
                assert np.array_equal(x[0], base["x"][0]), (series, name, "input differs")
        if series == "S1":
            records = read(src.with_suffix(".csv"))
            assert [r["phase"] for r in records] == ["pre", "cut", "r1", "r2", "r3", "r4", "final"]
            for r, snapshot in zip(records, [x[-1], *f]):
                assert key(r) == name and float(r["dt"]) == .002
                assert hashlib.sha256(snapshot.tobytes()).hexdigest() == r["hash"]
                assert int(r["Y"]) == len(set(r["pids"].split()))
        tag = name.split("_")[0]
        with np.load(Path("inputs") / ("L" + tag + ".npz")) as donor:
            normal = donor["n"]
            assert len(donor["ix"]) == m
        R, d, _ = fit(x[0, :m], x[-1, :m])
        body = largest(f[0])
        row = dict(series=series, name=name)
        for label, y in (("plus", f[-1]), ("minus", g[-1])):
            H, b, _ = reg(f[0], y, body)
            hit = measure(y, normal, H @ R, b @ R+d)
            if series == "S1" and label == "plus":
                assert hit["pids"] == records[-1]["pids"]
            row[label] = hit["Y"]
            row[label + "_ref"] = refs[series, name, label]
        return row


def main():
    if not __debug__:
        raise RuntimeError("Уберите Python -O, проверки обязательны")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("parent", type=Path)
    ap.add_argument("s1", type=Path)
    ap.add_argument("--workers", type=int, default=int(os.environ.get("WORKERS", "2")))
    ap.add_argument("--strict", action="store_true", help="требовать побайтное совпадение исходных файлов S1")
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--check-only", action="store_true", help="пропустить интегрирование")
    mode.add_argument("--smoke", action="store_true",
                      help="пересчитать 0m/1/0 с обоими знаками, без state родителя")
    args = ap.parse_args()
    if args.workers < 1:
        ap.error("workers >= 1")
    contact = args.parent.resolve() / "contact"
    root = args.s1.resolve()
    reference = manifest(root)
    for name, h in reference.items():
        if not name.startswith("state/") and sha(root / name) != h:
            raise ValueError(f"Изменён эталон S1: {name}")
    table = root / "results"
    state = root / "state"
    growth, pairs = state / "S1", state / "paired"
    base = contact / "state"
    names = sorted(key(r) for r in read(table / "input_S1.csv"))
    assert len(set(names)) == len(names) == 128
    sources = {"large": names, "largeH": [s for s in names if s.split("_")[1] == "0"],
               "S1": [s for s in names if s.split("_")[1] != "0"]}
    assert len(sources["largeH"]) == 32
    if args.smoke:
        sources = {"S1": ["0m_1_0"]}
    jobs = []
    for series, keys in sources.items():
        for name in keys:
            src = (state if series == "S1" else base) / series / (name+".npz")
            if series != "S1" and not src.is_file():
                raise FileNotFoundError(f"Сначала восстановите large и largeH у родителя: {src}")
            jobs.append((src, .004 if series == "large" else .002,
                         pairs / (series + "_" + src.name), series, name))
    refs = {(s, key(r), r["sign"]): int(r["Y"]) for s in sources
            for r in read(table / ("paired_"+s+".csv"))}
    with tempfile.TemporaryDirectory(prefix="s1-build-", dir=root) as work:
        tmp = Path(work)
        # Сборка выполняется отдельно, в родительский комплект ничего не записывается.
        local = tmp / "contact"
        local.mkdir()
        for path in contact.glob("*.py"):
            shutil.copyfile(path, local / path.name)
        shutil.copytree(contact / "inputs", local / "inputs")
        shutil.copytree(contact / "LJfast", local / "LJfast",
                        ignore=shutil.ignore_patterns("*.so", "__pycache__"))
        subprocess.run(["bash", "LJfast/build.sh"], cwd=local, check=True)
        sys.path.insert(0, str(local))
        current = Path.cwd()
        try:
            os.chdir(local)
            if not args.check_only:
                growth.mkdir(parents=True, exist_ok=True)
                pairs.mkdir(parents=True, exist_ok=True)
                os.environ["STATE"] = str(tmp / "stage")
                run_jobs(grow, [(k, tmp / "stage/S1", growth) for k in sources["S1"]
                                if args.smoke or not all((growth / (k+e)).is_file() for e in (".csv", ".npz"))],
                         args.workers)
                run_jobs(reverse, [(s, dt, d, tmp) for s, dt, d, _, _ in jobs if args.smoke or not d.exists()],
                         args.workers)
            expected = {p for p in reference if p.startswith("state/")}
            actual = {p.relative_to(root).as_posix() for p in state.rglob("*") if p.is_file()}
            assert len(expected) == 448
            if args.smoke:
                expected = {"state/S1/0m_1_0.csv", "state/S1/0m_1_0.npz",
                            "state/paired/S1_0m_1_0.npz"}
                assert expected <= actual
            else:
                assert actual == expected, (len(expected), len(actual))
            rows = [check_run(s, d, series, name, None if args.smoke else base, refs) for s, _, d, series, name in jobs]
        finally:
            os.chdir(current)
    report = root / "repeat"
    if args.smoke:
        report = report / "smoke"
    report.mkdir(parents=True, exist_ok=True)
    hashes = {p: sha(root / p) for p in sorted(expected)}
    changed = [p for p in hashes if hashes[p] != reference[p]]
    diff = {sign: sum(r[sign] != r[sign + "_ref"] for r in rows) for sign in ("plus", "minus")}
    with (report / "Y.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    (report / "SHA256SUMS").write_text("".join(f"{h}  {p}\n" for p, h in hashes.items()))
    if not args.smoke and not changed:
        subprocess.run([sys.executable, "-B", "check.py"], cwd=root, check=True)
    summary = dict(python=platform.python_version(), numpy=np.__version__, machine=platform.machine(),
                   verified_growth=len(sources["S1"]), verified_pairs=len(jobs), smoke=args.smoke,
                   comparison="different" if changed else "exact",
                   changed_files=changed, Y_changed=diff)
    (report / "comparison.json").write_text(json.dumps(summary, indent=2)+"\n")
    print("S1:", len(sources["S1"]), "growth,", len(jobs), "reverse. Changed files:",
          len(changed), "Y differences:", diff)
    if changed:
        print("Пересчёт отличается от архивного. Подробности в", report)
    if args.strict and (changed or any(diff.values())):
        raise SystemExit(1)


if __name__ == "__main__":
    main()

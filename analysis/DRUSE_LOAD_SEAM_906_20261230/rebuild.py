"""Replay the original research packages in clean trees, with explicit data transfers."""
import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

ROOT = Path(__file__).resolve().parent
ARCHIVES = json.loads((ROOT / "archives.json").read_text())
PACK = {key: ROOT / record["package"] for key, record in ARCHIVES.items()}
CYCLES = Path("analysis/DRUSE_906_20261230/Druse_Cycles_906")
PILOT = ("0m00", "0m000", "2p010", "3m011", "3m111")
KEYS = "gx gv fx fv keep fac thermo seed x v ix".split()
SEAM = {
    "paths.npz": "paths/box_3m101_p.npz",
    "refine.npz": "refine/box_3m101_p.npz",
    "free.npz": "paths/free_3m101_p.npz",
    "groups.csv": "tables/groups.csv",
    "seam.csv": "tables/seam.csv",
}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify(path, reference):
    actual = digest(path)
    if actual != reference:
        raise ValueError(f"SHA-256 mismatch {path}: {actual} != {reference}")
    return actual


def manifest(path):
    return {name: value for value, name in
            (line.split() for line in path.read_text().splitlines())}


def tracked(key):
    record, path = ARCHIVES[key], PACK[key]
    source = path / record["manifest"]
    verify(source, record["manifest_sha256"])
    expected = manifest(source)
    if source.parent == path:
        expected[source.name] = record["manifest_sha256"]
    if len(expected) != record["files"]:
        raise ValueError(f"{key}: incomplete manifest")
    for name in record["tracked"]:
        verify(path / name, expected[name])
    print(f"{key}: {len(record['tracked'])} tracked files verified")
    return expected


def previous():
    if "DRUSE_CYCLES" in os.environ:
        return Path(os.environ["DRUSE_CYCLES"]).resolve()
    for ancestor in ROOT.parents:
        if (ancestor / CYCLES / "data").is_dir():
            return ancestor / CYCLES
    raise FileNotFoundError(f"Check out {CYCLES}/data or set DRUSE_CYCLES")


def prepare(key, target, refs):
    """Reconstruct 21 inputs for Load, 16 for Stop, or 5 for Seam."""
    out = target / "input"
    out.mkdir()
    if key == "seam":
        sources = manifest(PACK["seam"] / "sources.sha256")
        for name, rel in SEAM.items():
            src = PACK["stop"] / rel
            verify(src, refs["stop"][rel])
            shutil.copyfile(src, out / name)
            verify(out / name, sources[f"input/{name}"])
        return len(SEAM)

    base = previous() / "data"
    g4 = manifest(PACK["load"] / "G4.sha256")
    starts = target / "starts"
    starts.mkdir()
    for path, expected in g4.items():
        tag = Path(path).parent.name
        src = base / tag / "run.npz"
        verify(src, expected)
        with np.load(src, allow_pickle=False) as data:
            np.savez(starts / f"{tag}.npz", **{k: data[k] for k in KEYS})
        verify(starts / f"{tag}.npz", refs["load"][f"starts/{tag}.npz"])
    if key == "load":
        for tag in PILOT:
            name = f"{tag}.npz"
            shutil.copyfile(base / tag / "run.npz", out / name)
            verify(out / name, refs[key][f"input/{name}"])
        return len(g4) + len(PILOT)

    for path, expected in manifest(PACK["stop"] / "sources.sha256").items():
        name = Path(path).name
        verify(starts / name, expected)
        with np.load(starts / name, allow_pickle=False) as data:
            if data["fx"].shape != (1672, 3) or data["fv"].shape != (1672, 3):
                raise ValueError(f"Incomplete cloud: {name}")
            np.savez(out / name, x=data["fx"], v=data["fv"])
        verify(out / name, refs[key][f"input/{name}"])
    shutil.rmtree(starts)  # Only the intermediate copies in this temporary directory.
    return len(g4)


def calibrate(tmp, refs):
    if os.environ.get("OPENBLAS_CORETYPE") != "SkylakeX":
        print("AVX-512F unavailable. Rerun on a compatible x86-64 host.", file=sys.stderr)
        raise SystemExit(78)
    probe = tmp / "probe"
    shutil.copytree(PACK["load"] / "code", probe / "code")
    subprocess.run([sys.executable, "code/assemble.py", "0"], cwd=probe, check=True)
    value = verify(probe / "starts/00.npz", refs["load"]["starts/00.npz"])
    print(f"Load 00 calibration exact: {value}")
    return value


def replay(key, tmp, refs, report):
    package = PACK[key]
    work = tmp / package.name
    work.mkdir()
    for name in ARCHIVES[key]["tracked"]:
        # No computed arrays, pair selection, result tables or rendered pages.
        if name.startswith("code/") or name.endswith((".md", ".sha256")) or name in (
                "SHA256SUMS", "replay.sh", "requirements.txt"):
            (work / name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(package / name, work / name)
    report["inputs"] = prepare(key, work, refs)
    if key != "seam":
        report["calibration_00_sha256"] = calibrate(tmp, refs)
    for mode in (["run", "check"] if key != "seam" else [""]):
        command = ["bash", "replay.sh"] + ([mode] if mode else [])
        subprocess.run(command, cwd=work, check=True)
    report["replay"] = "passed"
    # The manifest also covers the small results that were absent at launch.
    for name, expected in refs[key].items():
        verify(work / name, expected)
        if (package / name).exists():
            verify(package / name, expected)
    for name in refs[key]:
        dest = package / name
        if not dest.exists():
            dest.parent.mkdir(parents=True, exist_ok=True)
            (work / name).replace(dest)
    report.update(status="exact", verified_files=len(refs[key]),
                  npz_files=sum(name.endswith(".npz") for name in refs[key]))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("task", nargs="?", default="check", choices=["check", "calibrate", *PACK])
    key = cli.parse_args().task
    report = dict(task=key, status="failed", python=platform.python_version(),
                  system=platform.platform(), openblas=os.getenv("OPENBLAS_CORETYPE", "auto"),
                  commit=os.getenv("GITHUB_SHA"), jobs=int(os.environ.get("JOBS", 4)))
    try:
        if key in PACK:
            report["versions"] = {line.split("==")[0]: version(line.split("==")[0])
                                  for line in (PACK[key] / "requirements.txt").read_text().splitlines()}
        refs = {k: tracked(k) for k in PACK}
        with TemporaryDirectory(dir=ROOT) as temp:
            tmp = Path(temp)
            if key == "check":
                for mode in ("load", "stop"):
                    (tmp / mode).mkdir()
                    count = prepare(mode, tmp / mode, refs)
                    print(f"{mode}: {count} exact inputs")
                for name, rel in SEAM.items():
                    if refs["stop"][rel] != refs["seam"][f"input/{name}"]:
                        raise ValueError(f"Stop → Seam mismatch: {name}")
                print("Stop → Seam: 5 matching manifest entries. No simulation requested.")
            elif key == "calibrate":
                calibrate(tmp, refs)
            else:
                replay(key, tmp, refs, report)
    except (Exception, SystemExit) as exc:
        report["error"] = repr(exc)
        raise
    finally:
        if key in PACK:
            data = json.dumps(report, indent=2) + "\n"
            (PACK[key] / "rebuild.json").write_text(data)
            print(data)


if __name__ == "__main__":
    main()

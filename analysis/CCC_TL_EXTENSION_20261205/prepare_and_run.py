#!/usr/bin/env python3
"""Calibrate and run the pinned, unmodified CCC_SPARC author pipeline."""
from __future__ import annotations

import datetime as dt
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import time
import traceback
from urllib.request import Request, urlopen

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
VENDOR = HERE / "vendor" / "CCC_SPARC"
RUN_ID = os.environ.get("GITHUB_RUN_ID") or (
    "local-" + dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
)
ATTEMPT = os.environ.get("GITHUB_RUN_ATTEMPT", "1")
OUT = HERE / "runs" / RUN_ID
TMP = Path("/tmp") / ("ccc-sparc-" + RUN_ID)
FULL_DATA = TMP / "full_data"
CAL_DATA = TMP / "calibration_data"
AUTHOR_OUT = Path("/mnt/user-data/outputs")
DONOR_COMMIT = "0a1b208227def246b43c691569adb2ae88b44231"

DATA = {
    "SPARC_Lelli2016c.mrt": {
        "url": "https://astroweb.case.edu/SPARC/SPARC_Lelli2016c.mrt",
        "bytes": 28259,
        "sha256": "5aa0501f6b0d881fa579030e315e7b5b6ef561a5bd3a07472f9929c7e5728243",
        "alias": "SPARC_Lelli2016c_mrt.txt",
    },
    "MassModels_Lelli2016c.mrt": {
        "url": "https://astroweb.case.edu/SPARC/MassModels_Lelli2016c.mrt",
        "bytes": 269518,
        "sha256": "9108994b12cc401b94a1768beca61c53ec354779385c9c9cc571049f3043244c",
        "alias": "SPARC_MassModels_Lelli2016c_mrt.txt",
    },
}
OUTPUTS = (
    "fit_parameters.csv",
    "ic_smooth_ccc.csv",
    "ic_nfw2.csv",
)


def stamp():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def write_json(path: Path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2) + "\n")


def hash_file(path: Path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def download(url: str) -> bytes:
    request = Request(url, headers={"User-Agent": "vm-lab-CCC-SPARC-reproduction/1.0"})
    with urlopen(request, timeout=120) as response:
        if response.status != 200:
            raise RuntimeError(f"HTTP {response.status} for {url}")
        return response.read()


def materialize_data():
    FULL_DATA.mkdir(parents=True, exist_ok=True)
    manifest = {}
    for original_name, spec in DATA.items():
        raw = download(spec["url"])
        sha = hashlib.sha256(raw).hexdigest()
        if len(raw) != spec["bytes"] or sha != spec["sha256"]:
            raise AssertionError(
                f"SPARC input mismatch for {original_name}: "
                f"bytes={len(raw)}, sha256={sha}"
            )
        original_path = FULL_DATA / original_name
        original_path.write_bytes(raw)
        alias_path = FULL_DATA / spec["alias"]
        alias_path.write_bytes(raw)
        if alias_path.read_bytes() != raw:
            raise AssertionError("Author filename alias is not byte-identical")
        manifest[original_name] = {
            "url": spec["url"],
            "bytes": len(raw),
            "sha256": sha,
            "author_alias": spec["alias"],
            "alias_bytes_identical": True,
        }
    return manifest


def package_inventory():
    versions = {}
    for name in ("numpy", "scipy", "pandas", "matplotlib"):
        versions[name] = importlib.metadata.version(name)
    return {
        "python": sys.version,
        "platform": platform.platform(),
        "packages": versions,
        "runner_os": os.environ.get("RUNNER_OS"),
        "image_os": os.environ.get("ImageOS"),
        "threads": {
            key: os.environ.get(key)
            for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")
        },
        "executor": "GitHub Actions",
        "run_id": RUN_ID,
        "run_attempt": ATTEMPT,
    }


def expected_inventory(data_dir: Path):
    os.environ["SPARC_DATA"] = str(data_dir)
    if str(VENDOR) not in sys.path:
        sys.path.insert(0, str(VENDOR))
    import sparc_io as io

    table1 = io.load_table1()
    table2 = io.load_table2()
    point_counts = {
        str(name): int(count)
        for name, count in table2.groupby("Galaxy").size().items()
    }
    table1_names = {str(name) for name in table1.index}
    eligible = sorted(
        name for name, count in point_counts.items()
        if count >= 6 and name in table1_names
    )
    return point_counts, eligible, table1_names


def make_single_galaxy_data(full_dir: Path, output_dir: Path, galaxy: str):
    output_dir.mkdir(parents=True, exist_ok=True)
    table1_lines = (full_dir / "SPARC_Lelli2016c_mrt.txt").read_text().splitlines(keepends=True)
    table2_lines = (full_dir / "SPARC_MassModels_Lelli2016c_mrt.txt").read_text().splitlines(keepends=True)

    # These are the exact header skip counts in the pinned author's sparc_io.py.
    table1_header, table1_rows = table1_lines[:98], table1_lines[98:]
    table2_header, table2_rows = table2_lines[:25], table2_lines[25:]

    selected1 = [
        line for line in table1_rows
        if line.split() and line.split()[0].strip() == galaxy
    ]
    selected2 = [
        line for line in table2_rows
        if line[:11].strip() == galaxy
    ]
    if len(selected1) != 1 or not selected2:
        raise AssertionError(
            f"Cannot isolate calibration galaxy {galaxy}: "
            f"Table1={len(selected1)}, Table2={len(selected2)}"
        )

    (output_dir / "SPARC_Lelli2016c_mrt.txt").write_text(
        "".join(table1_header + selected1)
    )
    (output_dir / "SPARC_MassModels_Lelli2016c_mrt.txt").write_text(
        "".join(table2_header + selected2)
    )


def clear_author_output():
    shutil.rmtree(AUTHOR_OUT, ignore_errors=True)
    AUTHOR_OUT.mkdir(parents=True, exist_ok=True)


def run_author(data_dir: Path, stdout_path: Path, stderr_path: Path):
    env = os.environ.copy()
    env["SPARC_DATA"] = str(data_dir)
    env["MPLBACKEND"] = "Agg"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    clear_author_output()

    start = time.perf_counter()
    process = subprocess.run(
        [sys.executable, "regen_all.py"],
        cwd=VENDOR,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        errors="replace",
        check=False,
    )
    elapsed = time.perf_counter() - start

    stdout_path.parent.mkdir(parents=True, exist_ok=True)
    stdout_path.write_text(process.stdout)
    stderr_path.write_text(process.stderr)
    return process.returncode, elapsed


def copy_author_outputs(destination: Path):
    destination.mkdir(parents=True, exist_ok=True)
    manifest = {}
    for name in OUTPUTS:
        source = AUTHOR_OUT / name
        if not source.is_file() or source.stat().st_size == 0:
            raise FileNotFoundError(f"Missing or empty author output: {source}")
        target = destination / name
        shutil.copy2(source, target)
        manifest[name] = {
            "bytes": target.stat().st_size,
            "sha256": hash_file(target),
        }
    return manifest


def read_and_audit_outputs(output_dir: Path, expected: list[str]):
    import pandas as pd

    frames = {name: pd.read_csv(output_dir / name) for name in OUTPUTS}
    for name, frame in frames.items():
        if "Galaxy" not in frame.columns:
            raise AssertionError(f"{name} has no Galaxy column")
        if frame["Galaxy"].isna().any():
            raise AssertionError(f"{name} contains empty Galaxy identifiers")
        if frame["Galaxy"].duplicated().any():
            duplicates = (
                frame.loc[frame["Galaxy"].duplicated(), "Galaxy"]
                .astype(str).tolist()
            )
            raise AssertionError(f"{name} contains duplicate Galaxy rows: {duplicates}")

    galaxy_sets = {
        name: set(frame["Galaxy"].astype(str))
        for name, frame in frames.items()
    }
    if len({frozenset(values) for values in galaxy_sets.values()}) != 1:
        raise AssertionError("The three author CSVs do not contain the same Galaxy set")

    fitted = sorted(next(iter(galaxy_sets.values())))
    missing = sorted(set(expected) - set(fitted))
    unexpected = sorted(set(fitted) - set(expected))

    median_chi2r = {}
    columns = {
        "CCC_standard_chi2r": "ic_smooth_ccc.csv",
        "CCC_simple_chi2r": "ic_smooth_ccc.csv",
        "CCC_sharp_chi2r": "ic_smooth_ccc.csv",
        "MOND_smooth_chi2r": "ic_smooth_ccc.csv",
        "NFW_chi2r": "ic_smooth_ccc.csv",
        "NFW2_chi2r": "ic_nfw2.csv",
    }
    for column, filename in columns.items():
        frame = frames[filename]
        if column in frame.columns:
            values = pd.to_numeric(frame[column], errors="coerce").dropna()
            median_chi2r[column] = float(values.median()) if len(values) else None

    return {
        "expected_eligible_galaxies": len(expected),
        "fitted_galaxies": len(fitted),
        "missing_galaxies": missing,
        "unexpected_galaxies": unexpected,
        "coverage": "FULL" if not missing and not unexpected else "PARTIAL",
        "galaxy_names": fitted,
        "row_counts": {name: len(frame) for name, frame in frames.items()},
        "median_chi2r": median_chi2r,
        "upstream_silent_exception_skip": (
            "regen_all.py catches Exception and continues; the original exception "
            "for skipped galaxies is not available in its outputs."
        ),
    }


def donor_inventory():
    files = []
    for path in sorted(VENDOR.rglob("*")):
        if not path.is_file():
            continue
        relative = path.relative_to(VENDOR)
        if ".git" in relative.parts or "__pycache__" in relative.parts or path.suffix == ".pyc":
            continue
        files.append({
            "path": str(relative),
            "bytes": path.stat().st_size,
            "sha256": hash_file(path),
        })
    return files


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    start_wall = time.perf_counter()
    receipt = {
        "schema": "ccc-sparc-author-run-v1",
        "run_id": RUN_ID,
        "run_attempt": ATTEMPT,
        "started_at_utc": stamp(),
        "donor_repository": "rgupta-uottawa/CCC_SPARC",
        "donor_commit_expected": DONOR_COMMIT,
        "execution_status": "STARTED",
        "coverage_status": "NOT_EVALUATED",
        "scientific_acceptance": "OWNER_ONLY",
    }
    write_json(OUT / "run_receipt.json", receipt)

    try:
        if not VENDOR.is_dir():
            raise FileNotFoundError(f"Donor checkout not found: {VENDOR}")
        actual_donor_commit = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=VENDOR, text=True
        ).strip()
        if actual_donor_commit != DONOR_COMMIT:
            raise AssertionError(
                f"Donor SHA mismatch: expected {DONOR_COMMIT}, got {actual_donor_commit}"
            )
        if not (VENDOR / "regen_all.py").is_file():
            raise FileNotFoundError("Pinned donor has no root regen_all.py")

        source_files = donor_inventory()
        if not source_files or not any(row["path"] == "LICENSE" for row in source_files):
            raise AssertionError("Donor source or MIT LICENSE is missing")
        write_json(OUT / "source_manifest.json", {
            "repository": "rgupta-uottawa/CCC_SPARC",
            "commit": actual_donor_commit,
            "file_count": len(source_files),
            "files": source_files,
        })

        data_manifest = materialize_data()
        write_json(OUT / "input_data_manifest.json", {
            "dataset": "SPARC official public data",
            "source_page": "https://astroweb.case.edu/SPARC/",
            "files": data_manifest,
            "raw_data_retained_on_runner_only": True,
        })

        environment = package_inventory()
        write_json(OUT / "environment.json", environment)

        point_counts, eligible, table1_names = expected_inventory(FULL_DATA)
        if len(eligible) < 3:
            raise AssertionError(
                f"Only {len(eligible)} eligible galaxies; three calibration cases required"
            )
        ordered = sorted(eligible, key=lambda galaxy: (point_counts[galaxy], galaxy))
        indices = sorted(set((
            round((len(ordered) - 1) * 0.25),
            round((len(ordered) - 1) * 0.50),
            round((len(ordered) - 1) * 0.75),
        )))
        calibration_names = [ordered[index] for index in indices]
        if len(calibration_names) != 3:
            raise AssertionError(
                f"Expected three distinct calibration galaxies, got {calibration_names}"
            )

        calibration_records = []
        for galaxy in calibration_names:
            sample_dir = CAL_DATA / galaxy
            make_single_galaxy_data(FULL_DATA, sample_dir, galaxy)
            stdout_path = OUT / "calibration" / galaxy / "stdout.txt"
            stderr_path = OUT / "calibration" / galaxy / "stderr.txt"
            return_code, seconds = run_author(sample_dir, stdout_path, stderr_path)

            fitted_rows = 0
            if (AUTHOR_OUT / "ic_smooth_ccc.csv").is_file():
                import pandas as pd
                fitted_rows = len(pd.read_csv(AUTHOR_OUT / "ic_smooth_ccc.csv"))

            record = {
                "galaxy": galaxy,
                "rotation_curve_points": point_counts[galaxy],
                "wall_seconds": seconds,
                "exit_code": return_code,
                "fitted_rows": fitted_rows,
            }
            if return_code == 0 and fitted_rows == 1:
                record["outputs"] = copy_author_outputs(
                    OUT / "calibration" / galaxy / "outputs"
                )
            calibration_records.append(record)

        valid_calibrations = [
            row for row in calibration_records
            if row["exit_code"] == 0 and row["fitted_rows"] == 1
        ]
        if len(valid_calibrations) != 3:
            raise RuntimeError(
                "All three calibration runs must complete; details are in calibration records"
            )

        observed_rates = [row["wall_seconds"] for row in valid_calibrations]
        median_rate = sorted(observed_rates)[len(observed_rates) // 2]
        forecast = {
            "recorded_before_main_run": True,
            "created_at_utc": stamp(),
            "eligible_galaxies": len(eligible),
            "calibration": calibration_records,
            "expected_main_seconds": median_rate * len(eligible),
            "engineering_range_seconds": [
                min(observed_rates) * len(eligible),
                max(observed_rates) * len(eligible),
            ],
            "method": (
                "Median of three representative single-galaxy author-pipeline "
                "wall times multiplied by eligible galaxy count; range uses "
                "observed minimum and maximum rates."
            ),
            "limitations": (
                "Three-point calibration is an engineering estimate, not a "
                "statistical confidence interval. It is not a stop timer."
            ),
            "hard_runtime_limit_seconds": None,
        }
        write_json(OUT / "forecast.json", forecast)

        main_return_code, main_seconds = run_author(
            FULL_DATA,
            OUT / "stdout.txt",
            OUT / "stderr.txt",
        )
        if main_return_code != 0:
            raise RuntimeError(
                f"Unmodified author regen_all.py exited with code {main_return_code}"
            )

        output_manifest = copy_author_outputs(OUT / "outputs")
        audit = read_and_audit_outputs(OUT / "outputs", eligible)
        write_json(OUT / "audit.json", audit)

        receipt.update({
            "execution_status": "COMPLETED",
            "coverage_status": audit["coverage"],
            "finished_at_utc": stamp(),
            "exit_code": 0,
            "main_seconds": main_seconds,
            "forecast": forecast,
            "forecast_ratio": (
                main_seconds / forecast["expected_main_seconds"]
                if forecast["expected_main_seconds"] else None
            ),
            "calibration_seconds": sum(row["wall_seconds"] for row in calibration_records),
            "wall_seconds_including_calibration": time.perf_counter() - start_wall,
            "outputs": output_manifest,
            "audit": audit,
            "scientific_acceptance": "OWNER_ONLY",
        })
        write_json(OUT / "RESULTS.json", {
            "execution_status": receipt["execution_status"],
            "coverage_status": receipt["coverage_status"],
            "donor_commit": actual_donor_commit,
            "author_entrypoint": "regen_all.py",
            "main_seconds": main_seconds,
            "forecast_seconds": forecast["expected_main_seconds"],
            "forecast_ratio": receipt["forecast_ratio"],
            "fitted_galaxies": audit["fitted_galaxies"],
            "expected_eligible_galaxies": audit["expected_eligible_galaxies"],
            "missing_galaxies": audit["missing_galaxies"],
            "median_chi2r": audit["median_chi2r"],
            "scientific_acceptance": "OWNER_ONLY",
            "full_CCC_TL_or_BBN_reproduction": False,
        })
        write_json(OUT / "run_receipt.json", receipt)
        write_json(HERE / "LATEST.json", {
            "run_id": RUN_ID,
            "run_attempt": ATTEMPT,
            "source_commit": os.environ.get("GITHUB_SHA"),
            "donor_commit": actual_donor_commit,
            "execution_status": receipt["execution_status"],
            "coverage_status": receipt["coverage_status"],
            "results": f"runs/{RUN_ID}/RESULTS.json",
            "receipt": f"runs/{RUN_ID}/run_receipt.json",
        })
        print(json.dumps({
            "run_id": RUN_ID,
            "execution_status": receipt["execution_status"],
            "coverage_status": receipt["coverage_status"],
            "fitted_galaxies": audit["fitted_galaxies"],
            "expected_eligible_galaxies": audit["expected_eligible_galaxies"],
            "main_seconds": main_seconds,
            "forecast_seconds": forecast["expected_main_seconds"],
        }, ensure_ascii=False))
    except BaseException as error:
        receipt.update({
            "execution_status": "FAILED",
            "finished_at_utc": stamp(),
            "error_type": type(error).__name__,
            "error": str(error),
            "wall_seconds_including_failure": time.perf_counter() - start_wall,
        })
        write_json(OUT / "traceback.txt", {"traceback": traceback.format_exc()})
        write_json(OUT / "run_receipt.json", receipt)
        write_json(HERE / "LATEST.json", {
            "run_id": RUN_ID,
            "run_attempt": ATTEMPT,
            "source_commit": os.environ.get("GITHUB_SHA"),
            "donor_commit": DONOR_COMMIT,
            "execution_status": "FAILED",
            "results": f"runs/{RUN_ID}/RESULTS.json",
            "receipt": f"runs/{RUN_ID}/run_receipt.json",
        })
        raise


if __name__ == "__main__":
    main()

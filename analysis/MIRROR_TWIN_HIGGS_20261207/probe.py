"""Reproduce the external CLASS solver interface probe on two vm-lab #144 inputs."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import subprocess
from urllib.request import urlopen
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import numpy as np


DONOR = "f9e9ffd698af97e112b4c2c5d40a08cccffdd4a3"
ARCHIVE = "d503ee0f1f89c99c8560803dc46277d544ef15ba"
SOURCE = (f"https://raw.githubusercontent.com/IgorSabirov/vm-lab/{ARCHIVE}/"
          "reproductions/BBN_COSMO_20261120/results/44719756079/class")
INPUT_SHA = {
    "baseline": "58991c282e24851591fc0f9dc286659cb046924ba2b79444b661bc6c2830eedd",
    "extra": "cf74c7b515aab9029ca3d508951062fa29c5aa3967d939794413a4f88484a7e1",
}
ELLS = [200, 1000, 2000]
K_H_MPC = [0.01, 0.1, 0.2, 1.0]
Z = np.r_[0., np.geomspace(0.01, 1.e7, 150)]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_inputs(work, cache):
    configs = {}
    for case, expected in INPUT_SHA.items():
        dest = work / f"{case}.ini"
        if cache is None:
            with urlopen(f"{SOURCE}/{case}/parameters.ini", timeout=40) as response:
                dest.write_bytes(response.read())
        else:
            dest.write_bytes((cache / f"{case}.ini").read_bytes())
        if sha(dest) != expected:
            raise ValueError(f"{case}: archive hash mismatch")
        configs[case] = dict(tuple(map(str.strip, line.split("=", 1)))
                             for line in dest.read_text().splitlines() if "=" in line)
    return configs


def inspect_case(work, binary, name, params):
    case = work / name
    output = case / "output"
    output.mkdir(parents=True)
    ini = case / "probe.ini"
    ini.write_text("".join(f"{key} = {value}\n" for key, value in params.items()))
    with (case / "run.log").open("w") as log:
        subprocess.run([binary, ini.name], cwd=case, env={**os.environ, "OMP_NUM_THREADS": "1"},
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    log = (case / "run.log").read_text()
    if "Error running" in log or "[Twin Warning:]" in log:
        raise ValueError(f"{name}: donor reported an input or solver problem")
    tables = {}
    output_shas = {}
    for suffix in ("cl", "pk", "background", "thermodynamics"):
        path, = output.glob(f"*{suffix}.dat")
        output_shas[suffix] = sha(path)
        # Background includes extra columns in twin mode; read only z and H.
        cols = (0, 3) if suffix == "background" else None
        if suffix != "thermodynamics":
            table = np.loadtxt(path, usecols=cols)
            if not np.isfinite(table).all():
                raise ValueError(f"{name}: nonfinite {suffix}")
            tables[suffix] = table
    cl, pk, bg = (tables[key] for key in ("cl", "pk", "background"))
    if not np.array_equal(cl[:, 0], np.arange(2, 2501)) or (cl[:, 1] <= 0).any():
        raise ValueError(f"{name}: incomplete multipoles or invalid TT")
    if (pk <= 0).any() or np.any(np.diff(pk[:, 0]) <= 0):
        raise ValueError(f"{name}: invalid matter spectrum")
    if pk[0, 0] > min(K_H_MPC) or pk[-1, 0] < max(K_H_MPC):
        raise ValueError(f"{name}: k outside tabulated range")
    z, hubble = bg[::-1].T
    if np.any(np.diff(z) <= 0) or (hubble <= 0).any() or z[0] > Z[0] or z[-1] < Z[-1]:
        raise ValueError(f"{name}: invalid background support")
    sampled_h = np.exp(np.interp(np.log1p(Z), np.log1p(z), np.log(hubble)))
    helium = re.search(r"Y_He_twin=([\d.]+)", log)
    peak = re.search(r"TWIN recombination at z = ([\d.]+)", log)
    enabled = float(params["r_all_twin"]) > 0
    if bool(helium) != enabled or bool(peak) != enabled:
        raise ValueError(f"{name}: twin thermodynamics activation mismatch")
    summary = {
        "ini": params, "output_sha256": output_shas, "multipoles": len(cl),
        "D_TT": cl[np.asarray(ELLS) - 2, 1].tolist(),
        "P_z0": np.exp(np.interp(np.log(K_H_MPC), np.log(pk[:, 0]), np.log(pk[:, 1]))).tolist(),
        "YHe_twin_log_precision": float(helium[1]) if helium else None,
        "z_twin_visibility_max": float(peak[1]) if peak else None,
    }
    return summary, sampled_h


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("donor_git", type=Path, help="clone containing the pinned class_twin commit")
    parser.add_argument("work", type=Path, help="new directory for inputs, build, logs and outputs")
    parser.add_argument("--inputs", type=Path, help="offline copies of baseline.ini and extra.ini")
    args = parser.parse_args()
    work = args.work.resolve()
    work.mkdir(parents=True)
    configs = load_inputs(work, args.inputs)
    src = work / "source"
    src.mkdir()
    tar = work / "source.tar"
    subprocess.run(["git", "-C", args.donor_git, "archive", "-o", tar, DONOR], check=True)
    subprocess.run(["tar", "-xf", tar, "-C", src], check=True)
    with (work / "build.log").open("w") as log:
        subprocess.run(["make", "-j4", "class"], cwd=src, stdout=log, stderr=subprocess.STDOUT, check=True)
    base_ur = float(configs["baseline"]["N_ur"])
    delta_ur = float(configs["extra"]["N_ur"]) - base_ur
    # input.c assigns twin photons + three twin neutrinos using 7.4 (rounded).
    delta_twin = delta_ur * 7.4 / (3 + 1 / ((7 / 8) * (4 / 11) ** (4 / 3)))
    cases, backgrounds = {}, {}
    for name in ("baseline", "extra", "twin", "extra_fine", "twin_fine"):
        params = configs["baseline" if name == "baseline" else "extra"].copy()
        params.update({"root": "output/probe_", "output": "tCl,pCl,mPk", "P_k_max_h/Mpc": 1.0,
                       "write thermodynamics": "yes", "thermodynamics_verbose": 1, "r_all_twin": 0})
        if name.startswith("twin"):
            params.update({"N_ur": base_ur, "r_all_twin": 0.1, "Delta_N_twin": delta_twin,
                           "ratio_vev_twin": 3, "YHe_twin": "BBN", "nindex_idm_dr": 2,
                           "alpha_idm_dr": "0.9,1"})
        if name.endswith("_fine"):
            params.update({"k_step_sub": 0.025, "k_per_decade_for_pk": 40})
        cases[name], backgrounds[name] = inspect_case(work, src / "class", name, params)
    pairs = {}
    for suffix in ("", "_fine"):
        twin, extra = "twin" + suffix, "extra" + suffix
        pairs[twin] = {key + "_ratio_minus_1": (np.asarray(cases[twin][key]) / cases[extra][key] - 1).tolist()
                       for key in ("D_TT", "P_z0")}
        pairs[twin]["max_abs_H_ratio_minus_1"] = float(np.max(np.abs(backgrounds[twin] / backgrounds[extra] - 1)))
    with (work / "background_samples.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["z", *backgrounds])
        writer.writerows(zip(Z, *backgrounds.values()))
    # Preserve native angular/matter spectra and diagnostic logs for both resolutions.
    with ZipFile(work / "spectra.zip", "w") as archive:
        paths = [work / "background_samples.csv"]
        for name in cases:
            case = work / name
            paths.extend([case / "probe.ini", case / "run.log"])
            for suffix in ("cl", "pk"):
                path, = (case / "output").glob(f"*{suffix}.dat")
                paths.append(path)
        for path in paths:
            archive.writestr(ZipInfo(path.relative_to(work).as_posix()), path.read_bytes(),
                             compress_type=ZIP_DEFLATED)
    summary = {"kind": "exploratory_software_integration", "donor_commit": DONOR,
               "spectra_zip_sha256": sha(work / "spectra.zip"),
               "archive_commit": ARCHIVE, "archive_ini_sha256": INPUT_SHA, "ell": ELLS,
               "k_h_per_Mpc": K_H_MPC, "P_units": "(Mpc/h)^3", "background_grid": "0 plus 150 log-spaced z=0.01..1e7",
               "cc": subprocess.check_output(["gcc", "--version"], text=True).splitlines()[0],
               "machine": platform.machine(), "python": platform.python_version(), "numpy": np.__version__,
               "libc": platform.libc_ver(), "threads_per_run": 1, "binary_sha256": sha(src / "class"),
               "twin_BBN_table_sha256": sha(src / "bbn/sBBN_twin.dat"), "cases": cases, "comparisons": pairs}
    (work / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

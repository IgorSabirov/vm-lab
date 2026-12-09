"""Propagate the minimum fractions on the selected Fig. 10 contour with class_twin."""
import argparse
import csv
import json
from pathlib import Path
import sys
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import probe


def today(case, twin=False):
    """Read pinned CLASS background density columns at z=0, in common units."""
    path, = (case / "output").glob("*background.dat")
    columns = (0, 8, 9, 10, 16, 17, 18) if twin else (0, 8, 9, 10)
    data = np.loadtxt(path, usecols=columns)[-1]
    if data[0] != 0:
        raise ValueError("background must end at z=0")
    return data[1:]


def main(build, work):
    ref = json.loads((HERE.parent / "summary.json").read_text())
    panel = json.loads((HERE / "figure10.json").read_text())
    binary = (build / "source" / "class").resolve()
    old = json.loads((build / "summary.json").read_text())
    if (old["donor_commit"] != probe.DONOR or old["binary_sha256"] != probe.sha(binary)
        or probe.sha(binary.parent / "bbn/sBBN_twin.dat") != ref["twin_BBN_table_sha256"]):
        raise ValueError("first reproduce the pinned parent probe and use its build directory")
    work.mkdir(parents=True, exist_ok=False)
    base_ur = float(ref["cases"]["baseline"]["ini"]["N_ur"])
    delta_neff, = {p["delta_neff"] for p in panel["points"]}
    c_nu = (7/8)*(4/11)**(4/3)
    delta_input = delta_neff * 7.4 / (3 + 1/c_nu)
    cases, backgrounds, comparisons = {}, {}, {}
    archive = work / "spectra.zip"
    for resolution, template in [("default", "extra"), ("fine", "extra_fine")]:
        control = "free_" + resolution
        params = dict(ref["cases"][template]["ini"], N_ur=base_ur + delta_neff)
        cases[control], backgrounds[control] = probe.inspect_case(work, binary, control, params)
        rho_g, rho_b, _ = today(work / control)
        omega_g = float(params["omega_b"]) * rho_g / rho_b
        omega_dm = float(params["omega_cdm"])
        offset = c_nu * omega_g * delta_neff / omega_dm
        for point in panel["points"]:
            fraction = point["r_min"]
            name = f"r{round(100*fraction):02d}_" + resolution
            ini = dict(params, N_ur=base_ur, r_all_twin=fraction+offset,
                       Delta_N_twin=delta_input, ratio_vev_twin=point["ratio_vev"],
                       YHe_twin="BBN", nindex_idm_dr=2, alpha_idm_dr="0.9,1")
            cases[name], backgrounds[name] = probe.inspect_case(work, binary, name, ini)
            g, b, cold, twin_g, twin_nu, twin_b = today(work / name, twin=True)
            actual_r = twin_b / (cold + twin_b)
            actual_delta = (twin_g+twin_nu) / (c_nu*g)
            if not np.allclose([actual_r, actual_delta], [fraction, delta_neff], rtol=1e-8, atol=1e-12):
                raise ValueError(f"{name}: background disagrees with contour densities")
            cmp = {"control": control, "physical_r_today": actual_r, "delta_neff_actual": actual_delta,
                   "physical_beta_today": twin_b/b,
                   "max_abs_H_ratio_minus_1": float(np.max(np.abs(backgrounds[name]/backgrounds[control]-1)))}
            for k in ("D_TT", "P_z0"):
                cmp[k+"_pct"] = (100*(np.array(cases[name][k])/cases[control][k]-1)).tolist()
            comparisons[name] = cmp
    for case in cases.values():
        case["z_visibility_reported_by_solver"] = case.pop("z_twin_visibility_max")
    summary = dict(source_figure_sha256=panel["sha256"], donor_commit=probe.DONOR,
                   binary_sha256=probe.sha(binary), twin_BBN_table_sha256=ref["twin_BBN_table_sha256"],
                   parent_summary_sha256=probe.sha(HERE.parent/"summary.json"),
                   delta_neff=delta_neff, Delta_N_twin=delta_input,
                   k_h_per_Mpc=probe.K_H_MPC, ell=probe.ELLS, cases=cases, comparisons=comparisons)
    with (work/"background_samples.csv").open("w", newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow(["z", *backgrounds])
        writer.writerows(zip(probe.Z, *backgrounds.values()))
    with ZipFile(archive, "w") as out:
        paths = [work/"background_samples.csv"]
        for name in cases:
            case = work/name
            paths.extend([case/"probe.ini", case/"run.log"])
            for suffix in ("cl","pk"):
                path, = (case/"output").glob(f"*{suffix}.dat")
                paths.append(path)
        for path in paths:
            out.writestr(ZipInfo(path.relative_to(work).as_posix()), path.read_bytes(), compress_type=ZIP_DEFLATED)
    summary["spectra_zip_sha256"]=probe.sha(archive)
    (work/"summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent_build", type=Path)
    parser.add_argument("new_output", type=Path)
    args = parser.parse_args()
    main(args.parent_build.resolve(), args.new_output.resolve())

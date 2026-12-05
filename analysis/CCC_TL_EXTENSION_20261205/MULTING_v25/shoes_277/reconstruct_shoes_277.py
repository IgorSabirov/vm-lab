#!/usr/bin/env python3
"""Full SH0ES R22 distance-ladder reconstruction with its 277 Hubble-flow observations replaced by MULTING D_L(z).

The original SH0ES FITS files and covariance are read-only.  The original 47th
linear parameter (5 log10 H0) is removed from the Hubble-flow equations and
replaced by a nonlinear luminosity-distance prediction.  The remaining 46
calibration parameters are profiled analytically at every cosmology point.
"""
from __future__ import annotations
import argparse, csv, hashlib, json, os, sys, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.integrate import cumulative_trapezoid
from scipy.linalg import cholesky, cho_factor, cho_solve, solve_triangular
from scipy.optimize import least_squares

N_DATA = 3492
N_LINEAR = 46
N_HF = 277
HF_START = N_DATA - N_HF
MB_COLUMN = 42
H0_COLUMN = 46
C_KMS = 299792.458
C_LFS_SHA256 = "a42778672d25df7a559bd2949b1e412b99b2e35dd9a36895f6b38828be019172"
C_LFS_BYTES = 48781440
UPSTREAM_COMMIT = "82af1443540fa9e046c317545c9b93cbbad573f8"
MULTING_CORE_SHA256 = "72cd31926e3aad5577bd84825db0471ac7bf776c4fd6ce52d04ecf4c3d192bee"

def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()

def load_core(archive_dir: Path):
    core_path = archive_dir / "code" / "multing_core.py"
    if not core_path.is_file():
        raise FileNotFoundError(core_path)
    got = sha256(core_path)
    if got != MULTING_CORE_SHA256:
        raise RuntimeError(f"pinned MULTING core SHA mismatch: {got}")
    sys.path.insert(0, str(core_path.parent))
    sys.modules.pop("multing_core", None)
    import multing_core
    if Path(multing_core.__file__).resolve() != core_path.resolve():
        raise RuntimeError("imported a different multing_core.py")
    return multing_core, got

def locate(root: Path, rel: str) -> Path:
    p = root / rel
    if not p.is_file():
        raise FileNotFoundError(p)
    return p

def read_sources(shoes_root: Path):
    sdir = shoes_root / "SH0ES_Data"
    pdir = shoes_root / "Pantheon+_Data" / "4_DISTANCES_AND_COVAR"
    c_path = locate(sdir, "allc_shoes_ceph_topantheonwt6.0_112221.fits")
    l_path = locate(sdir, "alll_shoes_ceph_topantheonwt6.0_112221.fits")
    y_path = locate(sdir, "ally_shoes_ceph_topantheonwt6.0_112221.fits")
    table_path = locate(pdir, "Pantheon+SH0ES.dat")

    if c_path.stat().st_size != C_LFS_BYTES:
        raise RuntimeError(f"SH0ES C FITS size mismatch: {c_path.stat().st_size}")
    c_sha = sha256(c_path)
    if c_sha != C_LFS_SHA256:
        raise RuntimeError(f"SH0ES C FITS LFS SHA mismatch: {c_sha}")

    C = np.asarray(fits.getdata(c_path), dtype=np.float64)
    L = np.asarray(fits.getdata(l_path), dtype=np.float64)
    Y = np.asarray(fits.getdata(y_path), dtype=np.float64).reshape(-1)
    if C.shape != (N_DATA, N_DATA) or L.shape != (47, N_DATA) or Y.shape != (N_DATA,):
        raise RuntimeError(f"unexpected SH0ES shapes: C={C.shape}, L={L.shape}, Y={Y.shape}")

    asym = float(np.max(np.abs(C - C.T)))
    if asym > 2e-6:
        raise RuntimeError(f"SH0ES covariance is not symmetric: max|C-C.T|={asym}")
    C = 0.5 * (C + C.T)

    df = pd.read_csv(table_path, sep=r"\s+", comment="#")
    if "USED_IN_SH0ES_HF" not in df or "zHD" not in df or "zHEL" not in df:
        raise RuntimeError("Pantheon+SH0ES table lacks required HF/redshift columns")
    flag = pd.to_numeric(df["USED_IN_SH0ES_HF"], errors="coerce").fillna(0).astype(int).to_numpy() == 1
    hf = df.loc[flag].copy()
    hf.insert(0, "pantheon_table_row0", np.flatnonzero(flag))
    hf = hf.reset_index(drop=True)
    if len(hf) != N_HF:
        raise RuntimeError(f"expected 277 USED_IN_SH0ES_HF rows, got {len(hf)}")
    zhd = hf["zHD"].to_numpy(float)
    zhel = hf["zHEL"].to_numpy(float)
    if np.any(~np.isfinite(zhd)) or np.any(~np.isfinite(zhel)):
        raise RuntimeError("non-finite Pantheon+ redshift")
    if np.any(zhd <= 0.0233) or np.any(zhd >= 0.15):
        raise RuntimeError("HF selection has rows outside the R22 open interval 0.0233<zHD<0.15")
    if np.any(np.diff(zhd) < -1e-12):
        raise RuntimeError("USED_IN_SH0ES_HF rows are not in nondecreasing zHD order")
    unique_cid = int(hf["CID"].nunique())

    # The high-level FITS product does not include row labels. R22's HF block
    # is the final 277 observations; the public flag identifies the same 277
    # Pantheon+ rows. The ordered positional join is recorded explicitly.
    HF = np.arange(HF_START, N_DATA)
    if not np.allclose(L[H0_COLUMN, :HF_START], 0.0, atol=1e-7):
        raise RuntimeError("5logH0 is unexpectedly used outside the final 277 HF rows")
    if not np.allclose(L[H0_COLUMN, HF], -1.0, atol=1e-7):
        raise RuntimeError("final 277 rows do not have the expected -5logH0 coefficient")
    if not np.allclose(L[MB_COLUMN, HF], 1.0, atol=1e-7):
        raise RuntimeError("final 277 rows do not have the expected M_B coefficient")
    other = np.delete(L[:, HF], [MB_COLUMN, H0_COLUMN], axis=0)
    if np.max(np.abs(other)) > 1e-7:
        raise RuntimeError("unexpected nuisance coefficients in Hubble-flow rows")

    source_hashes = {
        "C_fits_sha256": c_sha,
        "L_fits_sha256": sha256(l_path),
        "Y_fits_sha256": sha256(y_path),
        "Pantheon+SH0ES_dat_sha256": sha256(table_path),
    }
    return C, L, Y, hf, HF, zhd, zhel, source_hashes, asym, unique_cid

def fit_original_linear(C, L, Y, chol):
    """Reproduce the released 47-parameter linear maximum-likelihood solution."""
    B = L.T
    Bw = solve_triangular(chol, B, lower=True, check_finite=False)
    yw = solve_triangular(chol, Y, lower=True, check_finite=False)
    fisher = Bw.T @ Bw
    fac = cho_factor(fisher, lower=True, check_finite=False)
    cov = cho_solve(fac, np.eye(47), check_finite=False)
    q = cov @ (Bw.T @ yw)
    rw = yw - Bw @ q
    chi2 = float(rw @ rw)
    q46 = float(q[H0_COLUMN])
    sigma_q46 = float(np.sqrt(cov[H0_COLUMN, H0_COLUMN]))
    h0 = 10.0 ** (q46 / 5.0)
    sigma_h0 = (np.log(10.0) / 5.0) * h0 * sigma_q46
    return {
        "parameters_q_47": q.tolist(),
        "M_B_column42_mag": float(q[MB_COLUMN]),
        "five_log10_H0": q46,
        "H0_km_s_Mpc": h0,
        "sigma_5log10_H0": sigma_q46,
        "sigma_H0_linearized_km_s_Mpc": float(sigma_h0),
        "chi2": chi2,
        "dof": N_DATA - 47,
        "reduced_chi2": chi2 / (N_DATA - 47),
        "parameter_covariance": cov,
        "whitened_residual": rw,
    }

def reference_shape(zhd, zpref, ngrid=2401):
    """Dimensionless f(z) for the R22 fiducial flat LCDM reference, Omega_m=0.30."""
    zmax = float(np.max(zhd))
    grid = np.unique(np.r_[np.linspace(0.0, zmax, ngrid), zhd])
    E = np.sqrt(0.30 * (1.0 + grid) ** 3 + 0.70)
    integral = cumulative_trapezoid(1.0 / E, grid, initial=0.0)
    dc_dimensionless = np.interp(zhd, grid, integral)
    return (1.0 + zpref) * dc_dimensionless / zhd

def multing_distances(core, pars, zhd, zpref, ngrid=2401):
    h0, beta1_scaled, beta2_scaled = map(float, pars)
    if not (40.0 < h0 < 100.0 and 0.0 <= beta1_scaled <= 10.0 and 0.0 <= beta2_scaled <= 40.0):
        raise FloatingPointError("parameters outside numerical domain")
    zmax = float(np.max(zhd))
    grid = np.unique(np.r_[np.linspace(0.0, zmax, ngrid), zhd])
    H = np.asarray(core.H_of_z_kms(grid, h0, beta1_scaled * 1e10,
                                  beta2_scaled * 1e17, 0.0), dtype=float)
    if H.shape != grid.shape or np.any(~np.isfinite(H)) or np.any(H <= 0):
        raise FloatingPointError("MULTING H(z)^2 became non-positive in 0<=z<=0.15")
    dc = cumulative_trapezoid(C_KMS / H, grid, initial=0.0)
    dc_i = np.interp(zhd, grid, dc)
    dl = (1.0 + zpref) * dc_i
    if np.any(~np.isfinite(dl)) or np.any(dl <= 0):
        raise FloatingPointError("non-positive MULTING luminosity distance")
    return dl, grid, H

def make_profile(C, L, Y, HF, chol):
    """Whiten the 46 calibration columns once; profile them exactly at each cosmology point."""
    A = L[:N_LINEAR, :].T
    Aw = solve_triangular(chol, A, lower=True, check_finite=False)
    fisher = Aw.T @ Aw
    fac = cho_factor(fisher, lower=True, check_finite=False)
    zbuf = None

    def profile(y_effective):
        yw = solve_triangular(chol, y_effective, lower=True, check_finite=False)
        qcal = cho_solve(fac, Aw.T @ yw, check_finite=False)
        rw = yw - Aw @ qcal
        return rw, qcal

    return profile, Aw, fisher

def fit_multing_variant(core, C, L, Y, hf, HF, zhd, zhel, chol, zpref_name,
                        starts=None, max_nfev=900):
    zpref = zhd if zpref_name == "zHD" else zhel
    fref = reference_shape(zhd, zpref)
    base_y = Y.copy()
    profile, Aw, fisher = make_profile(C, L, Y, HF, chol)

    def evaluate(p, return_details=False):
        try:
            dl, grid, Hgrid = multing_distances(core, p, zhd, zpref)
            arg = C_KMS * zhd * fref / dl
            if np.any(arg <= 0):
                raise FloatingPointError("non-positive distance ratio")
            ymod = base_y.copy()
            ymod[HF] = Y[HF] + 5.0 * np.log10(arg)
            rw, qcal = profile(ymod)
            if return_details:
                return rw, qcal, dl, grid, Hgrid, fref, ymod
            return rw
        except (FloatingPointError, ValueError, OverflowError):
            if return_details:
                raise
            return np.full(N_DATA, 1e6, dtype=float)

    if starts is None:
        starts = [[73.0, 1.4, 7.8], [73.0, 1.0, 5.5], [73.0, 1.9, 10.0]]
    candidates = []
    for x0 in starts:
        result = least_squares(
            evaluate, np.asarray(x0, dtype=float),
            bounds=([40.0, 0.0, 0.0], [100.0, 10.0, 40.0]),
            x_scale=np.asarray([70.0, 1.0, 8.0]),
            max_nfev=max_nfev,
            xtol=2e-9, ftol=2e-9, gtol=2e-9,
            diff_step=2e-5,
        )
        chi2 = float(result.fun @ result.fun)
        candidates.append((chi2, result))
    candidates.sort(key=lambda x: x[0])
    chi2, best = candidates[0]
    rw, qcal, dl, grid, Hgrid, fref, ymod = evaluate(best.x, True)
    J = np.asarray(best.jac, dtype=float)
    fisher_theta = J.T @ J
    cov_scaled = np.linalg.pinv(fisher_theta, rcond=1e-12)
    sig_scaled = np.sqrt(np.maximum(np.diag(cov_scaled), 0.0))
    corr = cov_scaled / np.outer(np.maximum(sig_scaled, 1e-300),
                                 np.maximum(sig_scaled, 1e-300))
    cond = float(np.linalg.cond(fisher_theta))
    dof = N_DATA - (N_LINEAR + 3)
    h0, b1s, b2s = map(float, best.x)

    return {
        "variant": zpref_name,
        "parameters": {
            "H0_today_km_s_Mpc": h0,
            "beta1": b1s * 1e10,
            "beta2": b2s * 1e17,
            "beta1_scaled_1e10": b1s,
            "beta2_scaled_1e17": b2s,
            "M_B0_mag_profiled": float(qcal[MB_COLUMN]),
        },
        "uncertainties_local_linear": {
            "H0_today_km_s_Mpc": float(sig_scaled[0]),
            "beta1": float(sig_scaled[1] * 1e10),
            "beta2": float(sig_scaled[2] * 1e17),
        },
        "parameter_correlation": corr.tolist(),
        "parameter_fisher_condition_number": cond,
        "chi2": chi2,
        "dof": dof,
        "reduced_chi2": chi2 / dof,
        "optimizer": {
            "success": bool(best.success),
            "message": str(best.message),
            "nfev": int(best.nfev),
            "n_starts": len(starts),
            "bounds_touched": {
                "H0_lower": bool(h0 < 40.0001),
                "H0_upper": bool(h0 > 99.9999),
                "beta1_lower": bool(b1s < 1e-5),
                "beta1_upper": bool(b1s > 9.9999),
                "beta2_lower": bool(b2s < 1e-5),
                "beta2_upper": bool(b2s > 39.999),
            },
        },
        "_qcal": qcal,
        "_raw_residual": ymod - L[:N_LINEAR, :].T @ qcal,
        "_whitened_residual": rw,
        "_dl": dl,
        "_fref": fref,
        "_ymod": ymod,
        "_grid": grid,
        "_Hgrid": Hgrid,
    }

def run_baseline_recovery(core, C, L, Y, HF, zhd, zpref, chol, original):
    """Check that the replacement algebra returns the original linear fit for its fiducial reference shape."""
    fref = reference_shape(zhd, zpref)
    profile, Aw, fisher = make_profile(C, L, Y, HF, chol)
    qh0 = float(original["five_log10_H0"])
    h0 = 10.0 ** (qh0 / 5.0)
    ymod = Y.copy()
    ymod[HF] = Y[HF] + 5.0 * np.log10(h0)
    rw, qcal = profile(ymod)
    chi2 = float(rw @ rw)
    qcal_full = original["parameters_q_47"][:N_LINEAR]
    return {
        "H0_from_original_linear_fit": float(h0),
        "chi2_original_47_parameter_fit": float(original["chi2"]),
        "chi2_reparameterized_fiducial_fit": chi2,
        "delta_chi2": chi2 - float(original["chi2"]),
        "max_abs_calibration_parameter_delta": float(np.max(np.abs(qcal - qcal_full))),
        "passed": bool(abs(chi2 - float(original["chi2"])) < 1e-6 and
                       np.max(np.abs(qcal - qcal_full)) < 1e-7),
    }

def write_csv(path, rows, fields=None):
    if not rows:
        raise ValueError(f"no rows for {path}")
    if fields is None:
        fields = list(rows[0].keys())
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shoes-root", required=True, help="Pinned PantheonPlusSH0ES/DataRelease checkout")
    ap.add_argument("--multing-archive", required=True, help="Pinned MULTING archive tree")
    ap.add_argument("--output-dir", required=True)
    ap.add_argument("--max-nfev", type=int, default=900)
    args = ap.parse_args()
    shoes_root = Path(args.shoes_root)
    out = Path(args.output_dir)
    data_dir = out / "data"
    run_dir = out / "runs" / os.environ.get("GITHUB_RUN_ID", "local")
    data_dir.mkdir(parents=True, exist_ok=True)
    run_dir.mkdir(parents=True, exist_ok=True)

    core, core_sha = load_core(Path(args.multing_archive))
    C, L, Y, hf, HF, zhd, zhel, hashes, c_asym, unique_cid = read_sources(shoes_root)

    # Preserve the actual full covariance and its SN/calibration cross terms.
    C_hf = C[np.ix_(HF, HF)].copy()
    C_cal_hf = C[:HF_START, :][:, HF].copy()
    np.savetxt(data_dir / "SH0ES_HF_COVARIANCE_277x277.csv", C_hf, delimiter=",", fmt="%.12g")
    np.savez_compressed(data_dir / "SH0ES_CALIBRATION_TO_HF_CROSS_COVARIANCE_3215x277.npz",
                        C_calibration_to_hf=C_cal_hf)
    np.savetxt(data_dir / "SH0ES_HF_DESIGN_BLOCK_47x277.csv", L[:, HF].T,
               delimiter=",", fmt="%.12g")

    # Preserve original source rows and the positional matrix-row crosswalk.
    rows = []
    for i, r in hf.iterrows():
        rows.append({
            "hf_order_0based": int(i),
            "matrix_row_0based": int(HF[i]),
            "pantheon_table_row_0based": int(r["pantheon_table_row0"]),
            "pantheon_table_line_1based": int(r["pantheon_table_row0"]) + 2,
            "CID": str(r["CID"]),
            "IDSURVEY": int(r["IDSURVEY"]),
            "zHD": float(r["zHD"]),
            "zCMB": float(r["zCMB"]),
            "zHEL": float(r["zHEL"]),
            "m_b_corr": float(r["m_b_corr"]),
            "m_b_corr_err_DIAG": float(r["m_b_corr_err_DIAG"]),
            "VPEC": float(r["VPEC"]),
            "VPECERR": float(r["VPECERR"]),
            "HOST_LOGMASS": float(r["HOST_LOGMASS"]),
            "matrix_Y": float(Y[HF[i]]),
        })
    write_csv(data_dir / "SH0ES_HUBBLE_FLOW_277_SOURCE_CROSSWALK.csv", rows)

    # The full 3492x3492 covariance is factorized exactly once.
    chol = cholesky(C, lower=True, check_finite=False, overwrite_a=True)
    original = fit_original_linear(C, L, Y, chol)
    if not np.isfinite(original["chi2"]):
        raise RuntimeError("original 47-parameter SH0ES linear fit is non-finite")

    # Baseline algebraic identity: with the fiducial reference shape, the
    # nonlinear substitution must reduce exactly to the original 47-param fit.
    baseline_checks = {}
    for pref_name, zpref in [("zHD", zhd), ("zHEL", zhel)]:
        baseline_checks[pref_name] = run_baseline_recovery(
            core, C, L, Y, HF, zhd, zpref, chol, original
        )
        if not baseline_checks[pref_name]["passed"]:
            raise RuntimeError(f"fiducial baseline-recovery identity failed for {pref_name}: "
                               f"{baseline_checks[pref_name]}")

    starts = [[73.0, 1.4, 7.8], [73.0, 1.0, 5.5], [73.0, 1.9, 10.0]]
    # Primary: Pantheon+ separates heliocentric flux redshift from the
    # Hubble-diagram integration redshift. R22's printed single-z form is a control.
    primary = fit_multing_variant(core, C, L, Y, hf, HF, zhd, zhel,
                                  chol, "zHEL", starts=starts, max_nfev=args.max_nfev)
    r22 = fit_multing_variant(core, C, L, Y, hf, HF, zhd, zhel,
                              chol, "zHD", starts=[starts[0], starts[1]],
                              max_nfev=args.max_nfev)

    dof_base = N_DATA - 47
    dof_multing = N_DATA - (N_LINEAR + 3)
    primary_chi2 = float(primary["chi2"])
    delta_chi2 = float(original["chi2"] - primary_chi2)
    k_base, k_mult = 47, 49
    aic_base = float(original["chi2"] + 2 * k_base)
    aic_mult = float(primary_chi2 + 2 * k_mult)
    bic_base = float(original["chi2"] + k_base * np.log(N_DATA))
    bic_mult = float(primary_chi2 + k_mult * np.log(N_DATA))

    # Reconstruct the observed standardized SN magnitudes encoded by Y under
    # R22's fiducial q0=-0.55, j0=1 reference, for transparent source checks.
    fref = reference_shape(zhd, zhd)
    mB_recon = Y[HF] + 25.0 + 5.0 * np.log10(C_KMS * zhd * fref)
    mag_diff = mB_recon - hf["m_b_corr"].to_numpy(float)
    residual_rows = []
    for i in range(N_HF):
        residual_rows.append({
            "hf_order_0based": i,
            "matrix_row_0based": int(HF[i]),
            "CID": str(hf.iloc[i]["CID"]),
            "zHD": float(zhd[i]),
            "zHEL": float(zhel[i]),
            "D_L_MULTING_R22_zHD_Mpc": float(primary["_dl"][i]),
            "D_L_MULTING_PPLUS_zHEL_Mpc": float(pplus["_dl"][i]),
            "Y_matrix": float(Y[HF[i]]),
            "mB_reconstructed_from_Y": float(mB_recon[i]),
            "m_b_corr_release": float(hf.iloc[i]["m_b_corr"]),
            "mB_reconstruction_minus_release": float(mag_diff[i]),
            "raw_HF_residual_MULTING": float(primary["_raw_residual"][HF[i]]),
        })
    write_csv(run_dir / "HUBBLE_FLOW_277_MULTING_PREDICTIONS.csv", residual_rows)

    # Save compact machine-readable results; do not retain Cholesky or 3492x3492 arrays.
    qprim = primary.pop("_qcal")
    rprim = primary.pop("_raw_residual")
    wprim = primary.pop("_whitened_residual")
    dlprim = primary.pop("_dl")
    fprim = primary.pop("_fref")
    yprim = primary.pop("_ymod")
    gridprim = primary.pop("_grid")
    Hprim = primary.pop("_Hgrid")
    qpplus = pplus.pop("_qcal")
    rpplus = pplus.pop("_raw_residual")
    wpplus = pplus.pop("_whitened_residual")
    dlpplus = pplus.pop("_dl")
    fpplus = pplus.pop("_fref")
    ypplus = pplus.pop("_ymod")
    gridpplus = pplus.pop("_grid")
    Hpplus = pplus.pop("_Hgrid")

    results = {
        "schema": "MULTING_v25_SH0ES_277_HUBBLE_FLOW_RECONSTRUCTION_v1",
        "status": "COMPUTED_PENDING_INDEPENDENT_REVIEW",
        "upstream": {
            "repository": "PantheonPlusSH0ES/DataRelease",
            "commit": UPSTREAM_COMMIT,
            "files": hashes,
            "full_C_fits_bytes": C_LFS_BYTES,
            "full_C_lfs_sha256": C_LFS_SHA256,
            "C_shape": [N_DATA, N_DATA],
            "L_shape": [47, N_DATA],
            "Y_shape": [N_DATA],
        },
        "MULTING": {
            "core_sha256": core_sha,
            "zref": 0.0,
            "H0_parameter": "H(0) in km s^-1 Mpc^-1",
            "distance_geometry": "spatially flat radial distance",
            "primary_luminosity_distance": "D_L=(1+zHD)c integral_0^zHD dz/H_MULTING(z)",
            "comparison_luminosity_distance": "D_L=(1+zHEL)c integral_0^zHD dz/H_MULTING(z), Pantheon+ redshift split",
            "Planck_scalings_inside_donor_core": True,
        },
        "sample": {
            "HF_observation_rows": N_HF,
            "unique_CID_count": unique_cid,
            "zHD_min": float(np.min(zhd)),
            "zHD_max": float(np.max(zhd)),
            "row_order": "the 277 rows with USED_IN_SH0ES_HF=1 in the pinned Pantheon+SH0ES.dat, preserving file order, joined positionally to SH0ES Y/L rows 3215..3491",
            "matrix_has_SN_names": False,
            "mapping_caveat": "FITS Y/L/C do not embed SN identifiers. The join is the canonical ordered HF block + exact 277-row flag count; it is not an ID-keyed join stored inside the FITS product.",
        },
        "likelihood": {
            "equation": "chi2=(Y_eff-L_cal q_cal)^T C_full^-1 (Y_eff-L_cal q_cal)",
            "covariance": "full original 3492x3492 SH0ES C, including all Cepheid/calibrator/HF covariances and cross-blocks",
            "linear_nuisance_parameters_profiled": N_LINEAR,
            "replaced_parameter": "q[46]=5log10(H0), removed from the Hubble-flow rows",
            "retained_SN_absolute_magnitude_parameter": "q[42]=M_B^0",
            "SH0ES_73.04_prior_applied": False,
            "reason_no_extra_H0_prior": "This joint distance ladder already contains the Cepheid/anchor calibration and the 277 HF observations used to derive the published SH0ES H0. Adding 73.04+/-1.04 would double count them.",
            "fiducial_reference": "flat LCDM Omega_m=0.30; its low-z expansion has q0=-0.55 and j0=1 as in R22 Eq.17/18",
        },
        "original_linear_SH0ES_baseline": {k: v for k, v in original.items()
            if k not in ("parameters_q_47", "parameter_covariance", "whitened_residual")},
        "fiducial_reparameterization_checks": baseline_checks,
        "MULTING_fit_R22_single_zHD": primary,
        "MULTING_fit_PantheonPlus_zHEL_prefactor": pplus,
        "comparison": {
            "delta_chi2_baseline_minus_MULTING_R22_zHD": delta_chi2,
            "AIC_baseline": aic_base,
            "AIC_MULTING": aic_mult,
            "delta_AIC_MULTING_minus_baseline": aic_mult - aic_base,
            "BIC_baseline": bic_base,
            "BIC_MULTING": bic_mult,
            "delta_BIC_MULTING_minus_baseline": bic_mult - bic_base,
            "baseline_parameters_k": k_base,
            "MULTING_parameters_k": k_mult,
            "dof_baseline": dof_base,
            "dof_MULTING": dof_multing,
            "warning": "AIC/BIC are descriptive conditional on the fixed source covariance and selection; they are not proof that the force law is physical.",
        },
        "source_crosswalk_diagnostics": {
            "matrix_HF_first_row": HF_START,
            "matrix_HF_last_row": N_DATA - 1,
            "Y_reconstructed_mB_minus_release_m_b_corr": {
                "mean_mag": float(np.mean(mag_diff)),
                "std_mag": float(np.std(mag_diff, ddof=1)),
                "median_mag": float(np.median(mag_diff)),
                "max_abs_mag": float(np.max(np.abs(mag_diff))),
                "note": "m_b_corr is a published column in the Pantheon+ table; this is a consistency diagnostic, not used as a replacement for the matrix Y."
            },
            "max_abs_C_asymmetry_before_symmetrization": c_asym,
            "C_full_cholesky": "PASS",
            "full_cross_covariances_preserved": True,
        },
        "scientific_boundaries": [
            "The SH0ES distance-ladder likelihood is used once; no separate 73.04+/-1.04 Gaussian H0 prior is added.",
            "Only the cosmological Hubble-flow relation is replaced. The Cepheid, geometric-anchor, calibrator-SN and calibration nuisance equations stay as released.",
            "The MULTING D_L integral assumes a spatially flat FLRW radial-distance relation; the author force law does not independently derive metric curvature or photon propagation.",
            "The donor core's Planck-dependent cluster scalings and accretion correction are retained unchanged.",
            "The result is a model fit to the released likelihood, not independent evidence for the force law.",
            "The canonical SN-name crosswalk is positional because the FITS product contains no row identifiers.",
        ],
    }
    (run_dir / "RESULTS.json").write_text(json.dumps(results, indent=2, sort_keys=True) + "\n")

    # Store the profiled nuisance parameter vectors and covariance blocks needed for follow-up.
    np.savetxt(run_dir / "MULTING_Q_CALIBRATION_46_R22_ZHD.csv", qprim, delimiter=",", fmt="%.15g")
    np.savetxt(run_dir / "MULTING_Q_CALIBRATION_46_PPLUS_ZHEL.csv", qpplus, delimiter=",", fmt="%.15g")
    np.savetxt(run_dir / "MULTING_FULL_RAW_RESIDUAL_3492_R22_ZHD.csv", rprim, delimiter=",", fmt="%.12g")
    np.savetxt(run_dir / "MULTING_FULL_RAW_RESIDUAL_3492_PPLUS_ZHEL.csv", rpplus, delimiter=",", fmt="%.12g")

    fitrows = [
        {"model": "SH0ES_original_linear", "H0": original["H0_km_s_Mpc"],
         "beta1": "", "beta2": "", "M_B": original["M_B_column42_mag"],
         "chi2": original["chi2"], "dof": original["dof"], "AIC": aic_base, "BIC": bic_base},
        {"model": "MULTING_R22_zHD", "H0": primary["parameters"]["H0_today_km_s_Mpc"],
         "beta1": primary["parameters"]["beta1"], "beta2": primary["parameters"]["beta2"],
         "M_B": primary["parameters"]["M_B0_mag_profiled"], "chi2": primary["chi2"],
         "dof": primary["dof"], "AIC": aic_mult, "BIC": bic_mult},
        {"model": "MULTING_PantheonPlus_zHEL", "H0": pplus["parameters"]["H0_today_km_s_Mpc"],
         "beta1": pplus["parameters"]["beta1"], "beta2": pplus["parameters"]["beta2"],
         "M_B": pplus["parameters"]["M_B0_mag_profiled"], "chi2": pplus["chi2"],
         "dof": pplus["dof"], "AIC": "", "BIC": ""},
    ]
    write_csv(run_dir / "FIT_COMPARISON.csv", fitrows)

    manifest = {
        "schema": "MULTING_v25_SH0ES_277_source_manifest_v1",
        "upstream_commit": UPSTREAM_COMMIT,
        "source_hashes": hashes,
        "C_lfs_sha256": C_LFS_SHA256,
        "C_lfs_bytes": C_LFS_BYTES,
        "MULTING_core_sha256": core_sha,
        "sample_size": N_HF,
        "unique_supernova_identifiers": unique_cid,
        "HF_matrix_rows_0based": [HF_START, N_DATA - 1],
        "outputs": {
            "source_crosswalk": sha256(data_dir / "SH0ES_HUBBLE_FLOW_277_SOURCE_CROSSWALK.csv"),
            "HF_covariance": sha256(data_dir / "SH0ES_HF_COVARIANCE_277x277.csv"),
            "calibration_HF_cross_covariance": sha256(data_dir / "SH0ES_CALIBRATION_TO_HF_CROSS_COVARIANCE_3215x277.npz"),
            "HF_design_block": sha256(data_dir / "SH0ES_HF_DESIGN_BLOCK_47x277.csv"),
            "results": sha256(run_dir / "RESULTS.json"),
        },
    }
    (data_dir / "SOURCE_MANIFEST.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    (run_dir / "RUN_SUMMARY.txt").write_text(
        f"Original SH0ES linear: H0={original['H0_km_s_Mpc']:.8f} +/- {original['sigma_H0_linearized_km_s_Mpc']:.8f}; "
        f"chi2={original['chi2']:.6f}/{original['dof']}\n"
        f"MULTING R22 zHD: H0={primary['parameters']['H0_today_km_s_Mpc']:.8f}; "
        f"beta1={primary['parameters']['beta1']:.8g}; beta2={primary['parameters']['beta2']:.8g}; "
        f"chi2={primary['chi2']:.6f}/{primary['dof']}\n"
        f"MULTING P+ zHEL: H0={pplus['parameters']['H0_today_km_s_Mpc']:.8f}; "
        f"beta1={pplus['parameters']['beta1']:.8g}; beta2={pplus['parameters']['beta2']:.8g}; "
        f"chi2={pplus['chi2']:.6f}/{pplus['dof']}\n"
    )
    print((run_dir / "RUN_SUMMARY.txt").read_text())

if __name__ == "__main__":
    main()

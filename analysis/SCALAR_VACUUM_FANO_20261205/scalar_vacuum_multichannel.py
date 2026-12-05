#!/usr/bin/env python3
"""Three-state N/S/G coupled-channel scalar-sector analysis.

This is a transparent numerical toy model, not a QCD fit. Energies are in GeV.
The four channels are pi-pi, K-Kbar, eta-eta, and eta-eta-prime. The eta-eta'
threshold is m_eta + m_eta_prime (not 2*m_eta_prime).

The code:
  * checks the exact rank-two coupling identity and its dark vector;
  * checks aligned and generic mass matrices;
  * builds an energy-dependent two-body self-energy on explicitly labelled
    Riemann sheets;
  * normalizes kappa so tr Gamma(E_norm) equals a user-specified input;
  * searches complex determinant zeros with residual and deduplication checks;
  * measures the perturbative dark-state width under a specified coupling
    deformation and fits its log-log exponent;
  * writes machine-readable JSON and CSV evidence.

No fitted hadronic couplings, dispersive subtraction constants, four-pion
amplitude, or physical background amplitude are supplied. Consequently, none
of the output is a physical resonance prediction.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import root

ComplexArray = NDArray[np.complex128]
FloatArray = NDArray[np.float64]


@dataclass(frozen=True)
class Channel:
    name: str
    mass_a: float
    mass_b: float

    @property
    def threshold(self) -> float:
        return self.mass_a + self.mass_b


CHANNELS = (
    Channel("pi_pi", 0.13957, 0.13957),
    Channel("K_Kbar", 0.49368, 0.49368),
    Channel("eta_eta", 0.54786, 0.54786),
    Channel("eta_eta_prime", 0.54786, 0.95778),
)

DEFAULT_PHI = 0.41
DEFAULT_BETA_GEV = 0.50
DEFAULT_E_NORM_GEV = 1.70
DEFAULT_TRACE_GAMMA_GEV = 0.65
DARK_VECTOR = np.array([2.0, -math.sqrt(2.0), -2.0], dtype=float)
DARK_VECTOR /= np.linalg.norm(DARK_VECTOR)


def coupling_matrix(phi: float = DEFAULT_PHI) -> FloatArray:
    """Return W with shape (3 internal states, 4 two-body channels)."""
    g_n = np.array([
        math.sqrt(3.0), 1.0, math.cos(phi) ** 2,
        math.sin(2.0 * phi) / math.sqrt(2.0),
    ])
    g_s = np.array([
        0.0, -math.sqrt(2.0), -math.sqrt(2.0) * math.sin(phi) ** 2,
        math.sin(2.0 * phi),
    ])
    g_g = np.array([math.sqrt(3.0), 2.0, 1.0, 0.0])
    return np.vstack((g_n, g_s, g_g)).astype(float)


def aligned_mass_matrix() -> FloatArray:
    """Illustrative symmetric matrix for which DARK_VECTOR is an eigenvector."""
    return np.array([
        [1.40, 0.05, 0.30606601717798213],
        [0.05, 1.70, -0.4035533905932738],
        [0.30606601717798213, -0.4035533905932738, 1.65],
    ], dtype=float)


def generic_mass_matrix() -> FloatArray:
    """A generic comparison matrix; it is not aligned to the dark vector."""
    return np.array([
        [1.40, 0.05, 0.20],
        [0.05, 1.70, -0.15],
        [0.20, -0.15, 1.65],
    ], dtype=float)


def deform_couplings(W: FloatArray, epsilon: float) -> FloatArray:
    """Apply the explicitly chosen G-row deformation from the research note.

    W_G,c -> W_G,c * (1-eps, 1, 1-eps/3, 1).
    This is a model perturbation, not a derived QCD/chiral-breaking operator.
    """
    out = np.array(W, dtype=float, copy=True)
    r = 1.0 - float(epsilon)
    out[2, :] *= np.array([r, 1.0, (r + 2.0) / 3.0, 1.0])
    return out


def channel_momentum(z: complex, channel: Channel, sheet_sign: int = 1) -> complex:
    """Analytic two-body momentum q(z) on a labelled sheet.

    q(z)=sqrt(z^2-(ma+mb)^2)*sqrt(z^2-(ma-mb)^2)/(2z).
    Principal square roots define the reference sheet; sheet_sign=-1 flips
    the channel momentum across that channel's unitarity cut.
    """
    z = complex(z)
    if abs(z) < 1e-14:
        raise ValueError("q(z) is singular at z=0")
    plus = channel.threshold
    minus = channel.mass_a - channel.mass_b
    q = np.sqrt(z * z - plus * plus + 0j)
    q *= np.sqrt(z * z - minus * minus + 0j)
    q /= 2.0 * z
    return int(sheet_sign) * complex(q)


def loop_function(
    z: complex,
    channel: Channel,
    kappa_squared: float,
    beta_gev: float = DEFAULT_BETA_GEV,
    sheet_sign: int = 1,
) -> complex:
    """Sigma_c(z) = -i kappa^2 q/z exp[-q^2/(4 beta^2)]."""
    q = channel_momentum(z, channel, sheet_sign)
    return (
        -1j * kappa_squared * q / complex(z)
        * np.exp(-(q * q) / (4.0 * beta_gev * beta_gev))
    )


def self_energy(
    z: complex,
    W: FloatArray,
    kappa_squared: float,
    beta_gev: float = DEFAULT_BETA_GEV,
    sheet: Sequence[int] = (1, 1, 1, 1),
) -> ComplexArray:
    """Return W diag(Sigma_c(z)) W^T."""
    if W.shape != (3, len(CHANNELS)):
        raise ValueError(f"W must have shape (3, {len(CHANNELS)}), got {W.shape}")
    if len(sheet) != len(CHANNELS) or any(s not in (-1, 1) for s in sheet):
        raise ValueError("sheet must contain one +/-1 sign per channel")
    loops = np.array([
        loop_function(z, c, kappa_squared, beta_gev, int(s))
        for c, s in zip(CHANNELS, sheet)
    ], dtype=complex)
    return (W.astype(complex) * loops[np.newaxis, :]) @ W.T


def phase_space_factor(E: float, channel: Channel, beta_gev: float) -> float:
    """q/E exp(-q^2/(4 beta^2)) for an open channel; zero if closed."""
    if E <= channel.threshold:
        return 0.0
    q = channel_momentum(complex(E, 1e-12), channel, 1)
    # On the upper rim above threshold q is real up to the tiny regulator.
    q_real = max(0.0, float(q.real))
    return (q_real / E) * math.exp(
        -(q_real * q_real) / (4.0 * beta_gev * beta_gev)
    )


def gamma_matrix(
    E: float,
    W: FloatArray,
    kappa_squared: float,
    beta_gev: float = DEFAULT_BETA_GEV,
) -> FloatArray:
    """Positive-semidefinite absorptive matrix Gamma(E)=-2 Im Sigma(E+i0)."""
    weights = np.array([
        2.0 * kappa_squared * phase_space_factor(E, c, beta_gev)
        for c in CHANNELS
    ])
    return (W * weights[np.newaxis, :]) @ W.T


def normalize_kappa_squared(
    W: FloatArray,
    target_trace_gamma_gev: float = DEFAULT_TRACE_GAMMA_GEV,
    energy_gev: float = DEFAULT_E_NORM_GEV,
    beta_gev: float = DEFAULT_BETA_GEV,
) -> float:
    """Set kappa^2 from tr Gamma(E_norm)=target; this is an input convention."""
    if target_trace_gamma_gev <= 0:
        raise ValueError("target trace Gamma must be positive")
    unit_gamma = gamma_matrix(energy_gev, W, 1.0, beta_gev)
    base = float(np.trace(unit_gamma))
    if base <= 0:
        raise ValueError("normalization energy has no open-channel phase space")
    return target_trace_gamma_gev / base


def determinant_value(
    z: complex,
    M0: FloatArray,
    W: FloatArray,
    kappa_squared: float,
    beta_gev: float,
    sheet: Sequence[int],
) -> complex:
    heff = M0.astype(complex) + self_energy(
        z, W, kappa_squared, beta_gev, sheet
    )
    return complex(np.linalg.det(complex(z) * np.eye(3) - heff))


def find_poles(
    M0: FloatArray,
    W: FloatArray,
    kappa_squared: float,
    beta_gev: float = DEFAULT_BETA_GEV,
    real_seeds: Sequence[float] = (0.85, 1.10, 1.35, 1.60, 1.90, 2.15),
    imag_seeds: Sequence[float] = (-0.03, -0.10, -0.22, -0.40),
    residual_tolerance: float = 1e-7,
    dedup_tolerance: float = 2e-5,
) -> list[dict]:
    """Search determinant zeros on all 2^4 labelled sheets.

    A returned item is only a numerical root candidate. It is retained only
    after convergence, finite-value, lower-half-plane and determinant-residual
    checks. The finite seed grid is not a proof that all poles were found.
    """
    found: list[dict] = []
    for mask in range(1 << len(CHANNELS)):
        sheet = tuple(-1 if (mask >> j) & 1 else 1 for j in range(len(CHANNELS)))

        def equations(x: FloatArray) -> FloatArray:
            z = complex(float(x[0]), float(x[1]))
            value = determinant_value(z, M0, W, kappa_squared, beta_gev, sheet)
            return np.array([value.real, value.imag], dtype=float)

        for re0 in real_seeds:
            for im0 in imag_seeds:
                result = root(equations, np.array([re0, im0], dtype=float), method="hybr")
                z = complex(float(result.x[0]), float(result.x[1]))
                if not result.success or not (math.isfinite(z.real) and math.isfinite(z.imag)):
                    continue
                if z.imag >= -1e-9 or z.real < 0.0 or z.real > 3.0:
                    continue
                residual = abs(determinant_value(
                    z, M0, W, kappa_squared, beta_gev, sheet
                ))
                if not math.isfinite(residual) or residual > residual_tolerance:
                    continue
                if any(
                    item["sheet"] == list(sheet)
                    and abs(complex(item["re"], item["im"]) - z) < dedup_tolerance
                    for item in found
                ):
                    continue
                found.append({
                    "re": z.real,
                    "im": z.imag,
                    "width": -2.0 * z.imag,
                    "sheet": list(sheet),
                    "determinant_residual": float(residual),
                    "solver_message": str(result.message),
                })
    found.sort(key=lambda item: (item["sheet"], item["re"], item["im"]))
    return found


def aligned_dark_state_diagnostics(
    M0: FloatArray, W: FloatArray, tolerance: float = 1e-10
) -> dict:
    d = DARK_VECTOR.copy()
    eigen_energy = float(d @ M0 @ d)
    coupling_residual = float(np.linalg.norm(W.T @ d))
    eigen_residual = float(np.linalg.norm(M0 @ d - eigen_energy * d))
    open_channels = [
        c.name for c in CHANNELS if eigen_energy > c.threshold
    ]
    return {
        "dark_vector": d.tolist(),
        "candidate_energy_gev": eigen_energy,
        "coupling_null_residual": coupling_residual,
        "mass_eigenvector_residual_gev": eigen_residual,
        "embedded_in_at_least_one_open_channel": bool(open_channels),
        "open_channels_at_candidate_energy": open_channels,
        "exact_bic_conditions_pass": bool(
            coupling_residual < tolerance
            and eigen_residual < tolerance
            and len(open_channels) > 0
        ),
    }


def projected_dark_width(
    E: float,
    W: FloatArray,
    kappa_squared: float,
    beta_gev: float = DEFAULT_BETA_GEV,
) -> float:
    """First-order d^T Gamma(E) d, not a fully solved complex pole width."""
    return float(DARK_VECTOR @ gamma_matrix(E, W, kappa_squared, beta_gev) @ DARK_VECTOR)


def width_scaling_scan(
    W0: FloatArray,
    E: float,
    kappa_squared: float,
    epsilons: Iterable[float] = (
        1e-4, 2e-4, 5e-4, 1e-3, 2e-3, 5e-3, 1e-2, 2e-2, 5e-2,
    ),
    beta_gev: float = DEFAULT_BETA_GEV,
) -> dict:
    rows = []
    for eps in epsilons:
        W_eps = deform_couplings(W0, float(eps))
        width = projected_dark_width(E, W_eps, kappa_squared, beta_gev)
        rows.append({
            "epsilon": float(eps),
            "projected_width_gev": width,
            "width_over_epsilon_squared": (
                width / (float(eps) ** 2) if eps != 0 else None
            ),
        })
    positive = [r for r in rows if r["projected_width_gev"] > 0]
    slope = None
    if len(positive) >= 3:
        slope = float(np.polyfit(
            np.log([r["epsilon"] for r in positive]),
            np.log([r["projected_width_gev"] for r in positive]),
            1,
        )[0])
    return {
        "interpretation": (
            "Projected first-order width d^T Gamma(E) d. It is not a "
            "numerically solved pole width; the deformation is imposed by "
            "deform_couplings and is not derived from QCD."
        ),
        "log_log_slope": slope,
        "rows": rows,
    }


def matrix_rank(W: FloatArray, tolerance: float = 1e-10) -> int:
    return int(np.linalg.matrix_rank(W, tol=tolerance))


def analyze(
    phi: float = DEFAULT_PHI,
    beta_gev: float = DEFAULT_BETA_GEV,
    e_norm_gev: float = DEFAULT_E_NORM_GEV,
    target_trace_gamma_gev: float = DEFAULT_TRACE_GAMMA_GEV,
    do_pole_search: bool = True,
) -> dict:
    W0 = coupling_matrix(phi)
    M_aligned = aligned_mass_matrix()
    M_generic = generic_mass_matrix()
    kappa_squared = normalize_kappa_squared(
        W0, target_trace_gamma_gev, e_norm_gev, beta_gev
    )
    dark = aligned_dark_state_diagnostics(M_aligned, W0)
    energy_dark = dark["candidate_energy_gev"]
    width_scan = width_scaling_scan(
        W0, energy_dark, kappa_squared, beta_gev=beta_gev
    )
    W_deformed = deform_couplings(W0, 0.05)

    # Identity residuals are evaluated numerically at the selected phi.
    row_identity = W0[0] - W0[1] / math.sqrt(2.0) - W0[2]
    gamma_norm = gamma_matrix(e_norm_gev, W0, kappa_squared, beta_gev)
    gamma_eigenvalues = np.linalg.eigvalsh(gamma_norm)

    aligned_poles = find_poles(
        M_aligned, W0, kappa_squared, beta_gev
    ) if do_pole_search else []
    generic_poles = find_poles(
        M_generic, W0, kappa_squared, beta_gev
    ) if do_pole_search else []

    return {
        "status": "NUMERICAL_TOY_ANALYSIS_NOT_QCD_FIT",
        "units": "GeV; couplings dimensionless; kappa_squared in GeV",
        "inputs": {
            "phi_rad": phi,
            "beta_gev": beta_gev,
            "normalization_energy_gev": e_norm_gev,
            "target_trace_gamma_gev": target_trace_gamma_gev,
            "kappa_squared_gev": kappa_squared,
            "kappa_is_fitted_input_not_prediction": True,
        },
        "channels": [
            {**asdict(c), "threshold_gev": c.threshold} for c in CHANNELS
        ],
        "coupling_matrix_W_rows_N_S_G": W0.tolist(),
        "coupling_rank": matrix_rank(W0),
        "exact_row_identity_residual": float(np.linalg.norm(row_identity)),
        "dark_vector": DARK_VECTOR.tolist(),
        "W_transpose_d_residual": float(np.linalg.norm(W0.T @ DARK_VECTOR)),
        "aligned_mass_matrix_GeV": M_aligned.tolist(),
        "aligned_dark_state": dark,
        "generic_mass_matrix_GeV": M_generic.tolist(),
        "generic_mass_dark_vector_residual_gev": float(np.linalg.norm(
            M_generic @ DARK_VECTOR
            - float(DARK_VECTOR @ M_generic @ DARK_VECTOR) * DARK_VECTOR
        )),
        "deformed_coupling_rank_at_epsilon_0_05": matrix_rank(W_deformed),
        "normalization_check": {
            "trace_gamma_gev": float(np.trace(gamma_norm)),
            "target_trace_gamma_gev": target_trace_gamma_gev,
            "gamma_eigenvalues_gev": gamma_eigenvalues.tolist(),
            "minimum_gamma_eigenvalue_gev": float(np.min(gamma_eigenvalues)),
        },
        "dark_width_scaling": width_scan,
        "pole_search": {
            "method": "scipy.optimize.root on Re/Im(det[zI-M0-Sigma(z)])",
            "sheets_searched": 2 ** len(CHANNELS),
            "finite_seed_grid": True,
            "completeness_claim": False,
            "aligned_mass_matrix_candidates": aligned_poles,
            "generic_mass_matrix_candidates": generic_poles,
        },
        "limitations": [
            "No QCD fit or physical resonance prediction is performed.",
            "The mass matrices and channel couplings are illustrative inputs.",
            "The normalization tr Gamma(1.70 GeV)=0.65 GeV fixes kappa_squared; it is not predicted.",
            "The self-energy includes a simple Gaussian-regulated two-body loop only.",
            "No dispersive subtraction constants or independent real-part counterterms are fitted.",
            "The four-pion channel and its substructure are absent.",
            "No production/transition background amplitude is included, so no physical Fano q is extracted.",
            "A finite multi-start root search cannot prove that all poles have been found.",
            "The epsilon deformation is a chosen perturbation, not a derived chiral-breaking operator.",
            "The projected dark width is first-order d^T Gamma d, not the full complex pole width.",
        ],
    }


def write_outputs(result: dict, output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    json_path = output_dir / "scalar_vacuum_multichannel_results.json"
    with json_path.open("w", encoding="utf-8") as handle:
        json.dump(result, handle, indent=2, ensure_ascii=False)
        handle.write("\n")

    pole_path = output_dir / "scalar_vacuum_multichannel_poles.csv"
    with pole_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "matrix_case", "re_gev", "im_gev", "width_gev",
                "sheet", "determinant_residual",
            ],
        )
        writer.writeheader()
        for case, key in (
            ("aligned", "aligned_mass_matrix_candidates"),
            ("generic", "generic_mass_matrix_candidates"),
        ):
            for pole in result["pole_search"][key]:
                writer.writerow({
                    "matrix_case": case,
                    "re_gev": pole["re"],
                    "im_gev": pole["im"],
                    "width_gev": pole["width"],
                    "sheet": ",".join(map(str, pole["sheet"])),
                    "determinant_residual": pole["determinant_residual"],
                })

    width_path = output_dir / "scalar_vacuum_dark_width_scan.csv"
    with width_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["epsilon", "projected_width_gev", "width_over_epsilon_squared"],
        )
        writer.writeheader()
        writer.writerows(result["dark_width_scaling"]["rows"])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phi", type=float, default=DEFAULT_PHI)
    parser.add_argument("--beta-gev", type=float, default=DEFAULT_BETA_GEV)
    parser.add_argument("--normalization-energy-gev", type=float, default=DEFAULT_E_NORM_GEV)
    parser.add_argument("--target-trace-gamma-gev", type=float, default=DEFAULT_TRACE_GAMMA_GEV)
    parser.add_argument("--output-dir", type=Path, default=Path("numerical-evidence/scalar-vacuum"))
    parser.add_argument("--skip-pole-search", action="store_true")
    args = parser.parse_args()

    result = analyze(
        phi=args.phi,
        beta_gev=args.beta_gev,
        e_norm_gev=args.normalization_energy_gev,
        target_trace_gamma_gev=args.target_trace_gamma_gev,
        do_pole_search=not args.skip_pole_search,
    )
    write_outputs(result, args.output_dir)
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()

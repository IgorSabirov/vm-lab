#!/usr/bin/env python3
"""Reproduce the two-level one-continuum BIC / Fano-like profile.

Requires NumPy. All energies are dimensionless toy-model units.
The physical N/S/G multichannel model is NOT fitted by this script.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def effective_hamiltonian(delta: float, m1: float = 1.0,
                          m2: float = 1.2, gamma_bright: float = 1.0):
    """Return H_eff = M - i Gamma/2, with one bright basis state."""
    M = np.array([[m1, delta], [delta, m2]], dtype=complex)
    W = np.array([[np.sqrt(gamma_bright)], [0.0]], dtype=complex)
    Gamma = W @ W.conj().T
    return M - 0.5j * Gamma, W


def scattering_amplitude(E: float, delta: float = 0.15,
                         m1: float = 1.0, m2: float = 1.2,
                         gamma_bright: float = 1.0) -> complex:
    """f=(S-1)/(2i), S=1-i W^dagger(E-H_eff)^-1 W."""
    H, W = effective_hamiltonian(delta, m1, m2, gamma_bright)
    resolvent = np.linalg.inv(E * np.eye(2, dtype=complex) - H)
    S = 1.0 - 1j * (W.conj().T @ resolvent @ W)[0, 0]
    return (S - 1.0) / (2j)


def cross_section(E: float, delta: float = 0.15,
                  m1: float = 1.0, m2: float = 1.2,
                  gamma_bright: float = 1.0) -> float:
    return float(abs(scattering_amplitude(
        E, delta, m1, m2, gamma_bright
    )) ** 2)


def pole_data(delta: float = 0.15, m1: float = 1.0,
              m2: float = 1.2, gamma_bright: float = 1.0):
    H, _ = effective_hamiltonian(delta, m1, m2, gamma_bright)
    poles = np.linalg.eigvals(H)
    poles = sorted(poles, key=lambda z: z.real)
    return [
        {"re": float(z.real), "im": float(z.imag),
         "width": float(-2.0 * z.imag)}
        for z in poles
    ]


def small_mixing_data(deltas=(0.01, 0.02, 0.05, 0.1, 0.2),
                      m1=1.0, m2=1.2, gamma_bright=1.0):
    H0, _ = effective_hamiltonian(0.0, m1, m2, gamma_bright)
    rows = []
    for delta in deltas:
        H, _ = effective_hamiltonian(delta, m1, m2, gamma_bright)
        widths = -2.0 * np.linalg.eigvals(H).imag
        narrow = float(np.min(widths))
        rows.append({
            "delta": float(delta),
            "minimum_width": narrow,
            "width_over_delta_squared": narrow / (delta * delta),
        })
    coefficient = gamma_bright / (
        (m2 - m1) ** 2 + (gamma_bright / 2.0) ** 2
    )
    return {"asymptotic_coefficient": coefficient, "rows": rows}


def build_results():
    params = {"m1": 1.0, "m2": 1.2, "delta": 0.15,
              "gamma_bright": 1.0}
    poles = pole_data(**{k: params[k] for k in
                         ("delta", "m1", "m2", "gamma_bright")})
    sample_energies = [1.10, 1.14, 1.16, 1.18, 1.19, 1.20,
                       1.21, 1.22, 1.23, 1.24, 1.26, 1.28, 1.30]
    profile = [{"E": E, "sigma": cross_section(E, **params)}
               for E in sample_energies]
    return {
        "status": "TOY_MODEL_COMPUTED_NOT_PHYSICAL_FIT",
        "units": "dimensionless toy energy and width units",
        "parameters": params,
        "poles": poles,
        "amplitude_zero": 1.2,
        "amplitude_zero_is_bic": False,
        "selected_profile": profile,
        "small_mixing": small_mixing_data(),
        "fano_parameter_q": None,
        "fano_q_status": (
            "NOT_IDENTIFIED: a real textbook q requires a specified "
            "background/resonance decomposition; this exact two-pole "
            "amplitude is recorded as Fano-like interference only."
        ),
    }


def write_data():
    results = build_results()
    with (HERE / "toy_results.json").open("w", encoding="utf-8") as f:
        json.dump(results, f, indent=2, ensure_ascii=False)
        f.write("\n")

    energies = np.linspace(0.85, 1.45, 601)
    with (HERE / "toy_profile.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["E", "sigma", "delta", "m1", "m2", "gamma_bright"])
        for E in energies:
            writer.writerow([
                f"{E:.8f}", f"{cross_section(float(E)):.12g}",
                "0.15", "1.0", "1.2", "1.0"
            ])
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write-data", action="store_true",
                        help="write toy_results.json and toy_profile.csv")
    args = parser.parse_args()
    if args.write_data:
        print(json.dumps(write_data(), indent=2, ensure_ascii=False))
    else:
        print(json.dumps(build_results(), indent=2, ensure_ascii=False))

"""Two source-mode tests and a matched-moment BBN rate test.

Usage with a vm-lab checkout:
  python check.py --software /path/to/analysis/R135_PHYSICAL_SECTOR_X_20261120/full_run/software
"""
import argparse
from itertools import product
import json
from pathlib import Path
import sys
import numpy as np


def two_emitters():
    # Basis order |n0,n1>.  c_i removes an excitation in the source.
    states = list(product((0, 1), repeat=2))
    c = np.zeros((2, 4, 4))
    for col, s in enumerate(states):
        for i in range(2):
            if s[i]:
                out = list(s)
                out[i] = 0
                c[i, states.index(tuple(out)), col] = (-1)**sum(s[:i])
    u = np.array([1.0, 1.0]) / np.sqrt(2.0)
    orthogonal = np.array([1.0, -1.0]) / np.sqrt(2.0)
    C = np.tensordot(u, c, axes=1)
    full = np.eye(4)[states.index((1, 1))]
    first = C @ full
    first /= np.linalg.norm(first)
    tests = []
    for overlap_squared in [0.0, 0.25, 0.5, 0.75, 1.0]:
        v = np.sqrt(overlap_squared) * u + np.sqrt(1-overlap_squared) * orthogonal
        next_op = np.tensordot(v, c, axes=1)
        measured = float(np.linalg.norm(next_op @ first)**2)
        assert abs(measured - (1-overlap_squared)) < 2e-15
        tests.append([overlap_squared, measured])
    scale = 2 * C.T @ C  # In units of single emitter rate to that channel
    assert np.linalg.norm(C @ C) < 2e-15
    assert np.allclose(np.linalg.eigvalsh(scale), [0, 0, 2, 2])
    return {"N": 2, "first_rate_over_single_rate": float(full @ scale @ full),
            "spectrum_rate_over_single_rate": np.linalg.eigvalsh(scale).tolist(),
            "source_mode_overlap_squared_and_conditional_rate_fraction": tests}


def rate_test():
    from r135.neutrino_rates import BinnedSpectrum, ThermalSpectrum, nucleon_rates
    edges = np.array([0., 0.5, 1., 1.25, 1.75, 2.5, 3.])
    # Match number and energy moments including isotropic helicity normalization.
    weights = np.stack([np.diff(edges**p)/(p*2*np.pi**2) for p in (3, 4)])
    A = np.zeros(len(edges)-1)
    A[3] = .1
    B = np.zeros_like(A)
    B[[1, 5]] = np.linalg.solve(weights[:, [1, 5]], weights @ A)
    assert min(B) >= 0 and max(B) <= 1
    np.testing.assert_allclose(weights @ A, weights @ B, atol=1e-17, rtol=0)
    rows = {}
    for name, f in [("A", A), ("B", B)]:
        rate = nucleon_rates(1., ThermalSpectrum(1.), BinnedSpectrum(edges, f))
        rows[name] = {"occupations": f.tolist(), "number_energy": (weights @ f).tolist(),
                      "channels_s_inv": rate["channels_s_inv"],
                      "lambda_n_to_p_s_inv": rate["lambda_n_to_p_s_inv"],
                      "lambda_p_to_n_s_inv": rate["lambda_p_to_n_s_inv"]}
    key = "p_antinu_to_n_positron"
    assert rows["A"]["channels_s_inv"][key] == 0 and rows["B"]["channels_s_inv"][key] > 0
    return {"T_gamma_MeV": 1, "T_nu_e_MeV": 1, "mu_e_MeV": 0, "edges_MeV": edges.tolist(),
            "spectra": rows, "model": "single instant, diagnostic antinu spectra, static Born rates"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--software", type=Path, required=True)
    args = parser.parse_args()
    sys.path.insert(0, str(args.software.resolve()))
    print(json.dumps({"vm_lab_commit": "e49471ae3bb455ccbf8ed36044575a8a73986b20",
                      "mode_test": two_emitters(), "weak_test": rate_test()}, indent=2))

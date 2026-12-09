"""Finite-ring density dynamics. Run with Python 3.10+ and NumPy."""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import csv
import json
import math

import numpy as np

ROOT = Path(__file__).resolve().parent
LENGTH = 6
BETA = 1.0
TOL = 2e-10


def line(energy):
    return round(float(energy), 10) + 0.0


def normalized_error(first, second):
    return max((abs(first.get(key, 0) - second.get(key, 0))
                for key in first.keys() | second.keys()), default=0.0)


def single_particle_lines(energies, shift):
    occupation = 1 / (1 + np.exp(BETA * energies))
    result = defaultdict(float)
    for p, energy in enumerate(energies):
        dest = (p + shift) % LENGTH
        weight = 2 * occupation[p] * (1 - occupation[dest]) / LENGTH
        result[line(energies[dest] - energy)] += weight
    return dict(result)


def masks_and_energies(energies):
    orbitals = np.tile(energies, 2)
    masks = np.arange(2 ** len(orbitals))
    occupations = ((masks[:, None] >> np.arange(len(orbitals))) & 1)
    return occupations, occupations @ orbitals


def occupation_trace(energies, shift, occupation, weights):
    result = defaultdict(float)
    for src in range(2 * LENGTH):
        p = src % LENGTH
        dest = (src // LENGTH) * LENGTH + (p + shift) % LENGTH
        valid = (occupation[:, src] == 1) & (occupation[:, dest] == 0)
        gap = energies[dest % LENGTH] - energies[p]
        result[line(gap)] += float(weights[valid].sum()) / LENGTH
    return dict(result)


def wedge_two_one_body(matrix, pairs, index):
    """Second quantization of a one-body operator in the position basis."""
    result = np.zeros((len(pairs), len(pairs)), dtype=complex)
    for col, (left, right) in enumerate(pairs):
        for new in range(matrix.shape[0]):
            if new != right:
                row = index[tuple(sorted((new, right)))]
                result[row, col] += (1 if new < right else -1) * matrix[new, left]
            if new != left:
                row = index[tuple(sorted((left, new)))]
                result[row, col] += (1 if left < new else -1) * matrix[new, right]
    return result


def real_space_canonical(h_position, shift, pairs, index):
    h_two = wedge_two_one_body(h_position, pairs, index)
    energy, vectors = np.linalg.eigh(h_two)
    weights = np.exp(-BETA * energy)
    weights /= weights.sum()
    phase = np.exp(2j * np.pi * shift * np.arange(LENGTH) / LENGTH)
    rho_diagonal = np.array([phase[i % LENGTH] + phase[j % LENGTH] for i, j in pairs])
    rho = vectors.conj().T @ (rho_diagonal[:, None] * vectors)
    result = defaultdict(float)
    for final, initial in np.argwhere(np.abs(rho) > 1e-8):
        gap = energy[final] - energy[initial]
        result[line(gap)] += float(abs(rho[final, initial])**2 * weights[initial]) / LENGTH
    return dict(result)


def direct_incidence():
    identity = np.eye(LENGTH)
    d = np.roll(identity, 1, axis=0) - identity
    zero = np.zeros_like(d)
    dirac = np.block([[zero, d.T], [d, zero]])
    energy, basis = np.linalg.eigh(dirac)
    return (basis * np.abs(energy)) @ basis.T


def pauli_example():
    # SI values. One solar mass and the parsec at the stated precision.
    density = 0.1 * 1.98847e30 / (3.085677581491367e16 ** 3)
    speed = 30000.0
    hbar = 1.054571817e-34
    mass_kg = (6 * math.pi**2 * hbar**3 * density / (2 * speed**3))**0.25
    return mass_kg * 299792458.0**2 / 1.602176634e-19


def long_wavelength_limit():
    # Normalize by static spectral weight so the answer is a frequency.
    rows = []
    for length in (6, 12, 24, 48, 96, 192, 384, 768, 1536):
        q = 2 * np.pi / length
        p = q * np.arange(length)
        energy = 2 * np.abs(np.sin(p / 2))
        f = 1 / (1 + np.exp(BETA * energy))
        weights = f * (1 - np.roll(f, -1))
        gaps = np.roll(energy, -1) - energy
        rms = np.sqrt(np.average(gaps**2, weights=weights))
        rows.append((length, q, rms, rms / q))
    nodes, weights = np.polynomial.legendre.leggauss(80)
    # The dispersion is even. Integrate on [0,pi], away from its cusp.
    p = (nodes + 1) * np.pi / 2
    f = 1 / (1 + np.exp(BETA * 2 * np.sin(p / 2)))
    v_rms = np.sqrt(np.average(np.cos(p / 2)**2, weights=weights * f * (1 - f)))
    assert abs(rows[-1][-1] - v_rms) < 2e-5
    with (ROOT / "long_wavelength.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(("cells", "q", "omega_rms", "omega_rms_over_q"))
        writer.writerows(rows)
    return float(v_rms)


def main():
    native = 2 * np.abs(np.sin(np.pi * np.arange(LENGTH) / LENGTH))
    # Swap both members of the |p|=1 and |p|=2 doublets, leaving p=0,pi fixed.
    control = native[[0, 2, 1, 3, 5, 4]]
    assert np.allclose(np.sort(native), np.sort(control))
    cells = np.arange(LENGTH)
    fourier = np.exp(2j * np.pi * np.outer(cells, cells) / LENGTH) / math.sqrt(LENGTH)
    pairs = list(combinations(range(2 * LENGTH), 2))
    index = {pair: j for j, pair in enumerate(pairs)}
    rows = []
    summary = {"L": LENGTH, "beta": BETA, "mu": 0.0, "units": "hbar=k_B=cell spacing=energy unit=1",
               "pauli_example_eV_c2": pauli_example(),
               "continuum_rms_velocity": long_wavelength_limit(), "models": {}}
    for name, energies in [("Q06", native), ("isospectral_control", control)]:
        h_block = (fourier * energies) @ fourier.conj().T
        h = np.kron(np.eye(2), h_block)
        if name == "Q06":
            np.testing.assert_allclose(h, direct_incidence(), atol=2e-14)
            h = direct_incidence()
        occ, all_e = masks_and_energies(energies)
        boltzmann = np.exp(-BETA * all_e)
        weights = boltzmann / boltzmann.sum()
        pair_weights = boltzmann * (occ.sum(axis=1) == 2)
        z_two = pair_weights.sum()
        pair_weights /= z_two
        metrics = {"Z": float(boltzmann.sum()), "Z2": float(z_two),
                   "mean_number": float(weights @ occ.sum(axis=1)),
                   "entropy": float(-weights @ np.log(weights)), "shifts": {}}
        for shift in range(1, LENGTH // 2 + 1):
            analytic = single_particle_lines(energies, shift)
            enumerated = occupation_trace(energies, shift, occ, weights)
            canonical = occupation_trace(energies, shift, occ, pair_weights)
            real_space = real_space_canonical(h, shift, pairs, index)
            grand_error = normalized_error(analytic, enumerated)
            pair_error = normalized_error(canonical, real_space)
            balance_error = max(abs(w * math.exp(-BETA * gap) - analytic[-gap])
                                for gap, w in analytic.items())
            assert max(grand_error, pair_error, balance_error) < TOL
            metrics["shifts"][shift] = {
                "S_equal_time": sum(analytic.values()),
                "abs_frequency_rms": math.sqrt(sum(k*k*v for k, v in analytic.items())
                                               / sum(analytic.values())),
                "positive_lines": sorted(gap for gap in analytic if gap > 0),
                "max_grand_trace_error": grand_error, "max_canonical_real_space_error": pair_error,
                "max_detailed_balance_error_using_rounded_frequencies": balance_error}
            for ensemble, spec in [("grand", analytic), ("canonical_N2", canonical)]:
                rows.extend((name, ensemble, shift, k, w) for k, w in sorted(spec.items()))
        summary["models"][name] = metrics
    q06, other = summary["models"].values()
    for field in ("Z", "Z2", "mean_number", "entropy"):
        assert abs(q06[field] - other[field]) < 1e-11
    assert q06["shifts"][1]["positive_lines"] != other["shifts"][1]["positive_lines"]
    with (ROOT / "spectra.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(("model", "ensemble", "momentum_index", "omega", "line_weight_per_cell"))
        writer.writerows(rows)
    (ROOT / "checks.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

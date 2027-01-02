"""L=8 open ANNNI: nested perturbation theory and an independent 256-state ED."""
import csv
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

OUT = Path(__file__).resolve().parent
FIELDS = ("0.01", "0.004", "0.002", "0.001", "0.0005", "0.0002")


def kernel_coefficients(scaled_energy, flips, level):
    """E(h) = level/25 + mu*h**2 + nu*h**4 for each kernel doublet."""
    inside = np.flatnonzero(scaled_energy == level)
    outside = np.flatnonzero(scaled_energy != level)
    a = flips[np.ix_(inside, inside)]
    b = flips[np.ix_(outside, inside)]
    f = flips[np.ix_(outside, outside)]
    resolvent = 25.0 / (level - scaled_energy[outside])
    rb = resolvent[:, None] * b
    d = b.T @ rb
    metric = rb.T @ rb
    frb = f @ rb
    j3 = rb.T @ frb
    j4 = frb.T @ (resolvent[:, None] * frb)
    linear, basis = np.linalg.eigh(a)
    active = abs(linear) > 1e-10
    kernel = basis[:, ~active]
    modes = basis[:, active]
    t = (modes * (-1 / linear[active])) @ modes.T
    assert kernel.shape[1] == 6
    parity = np.array([(-1)**int(x).bit_count() for x in inside])
    assert np.allclose(parity[:, None] * kernel, -kernel)
    assert np.linalg.norm(kernel.T @ (j3 + d @ t @ d) @ kernel) < 1e-9
    second, vec = np.linalg.eigh(kernel.T @ d @ kernel)
    result = []
    for start in range(0, len(second), 2):
        sl = slice(start, start + 2)
        assert np.ptp(second[sl]) < 1e-10
        mu = second[sl].mean()
        pair = kernel @ vec[:, sl]
        td = t @ d
        parts = (j4, -mu * metric, j3 @ td + td.T @ j3,
                 td.T @ (d - mu * np.eye(len(inside))) @ td)
        projected = [pair.T @ term @ pair for term in parts]
        quartic = np.linalg.eigvalsh(sum(projected))
        assert np.ptp(quartic) < 1e-8
        result.append((mu, *(np.trace(term) / 2 for term in projected), quartic.mean()))
    return result


def compare_exact(scaled_energy, flips, neighbors, level, coefficients):
    diagonal = (scaled_energy - level) / 25
    for field in FIELDS:
        h = np.longdouble(field)
        eigenvalues, eigenvectors = eigh(np.diag(diagonal) + float(h) * flips)
        chosen = set()
        for branch, (mu, *_, nu) in enumerate(coefficients, start=1):
            indices = np.argsort(abs(eigenvalues - mu * float(h)**2))[:2]
            assert chosen.isdisjoint(indices)
            chosen.update(indices)
            shifts = []
            for j in indices:
                state = eigenvectors[:, j].astype(np.longdouble)
                # Center and apply H explicitly to retain precision for the h^4 residual.
                diagonal_part = np.sum((scaled_energy - level) * state**2) / 25
                flip_part = np.sum(state[:, None] * state[neighbors])
                shifts.append((diagonal_part - h * flip_part) / (state @ state))
            shift = np.mean(shifts)
            finite_mu = shift / h**2
            empirical_nu = (finite_mu - mu) / h**2
            yield (branch, field, float(shift), float(np.ptp(shifts)), float(finite_mu),
                   float(empirical_nu), float(empirical_nu - nu),
                   float(100 * abs((finite_mu - mu) / mu)))


def write_csv(name, header, rows):
    with (OUT / name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    length = 8
    masks = np.arange(1 << length)
    sites = np.arange(length)
    spins = 1 - 2 * ((masks[:, None] >> sites) & 1)
    nn = (spins[:, :-1] * spins[:, 1:]).sum(axis=1)
    nnn = (spins[:, :-2] * spins[:, 2:]).sum(axis=1)
    scaled_energy = -25 * nn + 26 * nnn
    neighbors = masks[:, None] ^ (1 << sites)
    flips = np.zeros((len(masks), len(masks)))
    flips[masks[:, None], neighbors] = -1
    branches, ed = [], []
    for shell, level in (("low", -77), ("high", -27)):
        coefficients = kernel_coefficients(scaled_energy, flips, level)
        for i, row in enumerate(coefficients, start=1):
            branches.append((shell, i, *row))
        ed.extend((shell, *row) for row in
                  compare_exact(scaled_energy, flips, neighbors, level, coefficients))
    write_csv("branches_L8.csv", "shell branch mu J4 minus_mu_N J3_T_D_plus_adj D_T_D_minus_mu_T_D nu", branches)
    write_csv("branches_ED_L8.csv", "shell branch h mean_E_minus_E0 doublet_spread mu_ED nu_ED nu_ED_minus_nu quadratic_error_pct", ed)


if __name__ == "__main__":
    main()

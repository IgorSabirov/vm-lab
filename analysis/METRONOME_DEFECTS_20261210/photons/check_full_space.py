"""Find the most central mode in an energy window without any symmetry projection."""
import csv

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

from point_defect import DATA, bulk_reference, frequencies, material, operator


def modes_in_window(laplacian, eps, ref, width, v0):
    # The small offset avoids a singular factorization at the exact M doublet.
    shift = (2 * np.pi * (ref + 0.00011)) ** 2
    count = 64
    while True:
        values, fields = eigsh(laplacian, M=sparse.diags(eps, format="csc"),
                               k=count, sigma=shift, v0=v0, tol=1e-11)
        freq = frequencies(values)
        if freq.min() < ref - width and freq.max() > ref + width:
            inside = np.abs(freq - ref) < width
            order = np.argsort(freq[inside])
            return freq[inside][order], fields[:, inside][:, order]
        count *= 2


def run(size, res):
    laplacian = operator(size, res)
    ref = bulk_reference(res)
    v0 = np.random.default_rng(71).normal(size=laplacian.shape[0])
    rows = []
    for radius in (0.224, 0.275):
        eps, center = material(size, res, radius)
        freq, fields = modes_in_window(laplacian, eps, ref, 0.025, v0)
        # Inside each degenerate eigenspace the solver may rotate the fields.
        # Maximize the central energy fraction over the full eigenspace.
        groups = np.split(np.arange(len(freq)), np.flatnonzero(np.diff(freq) > 1e-8) + 1)
        best_fraction = -1.0
        for group in groups:
            local_field = np.sqrt(eps[center, None]) * fields[center][:, group]
            fractions, coefficients = np.linalg.eigh(local_field.T @ local_field)
            if fractions[-1] > best_fraction:
                best_fraction = fractions[-1]
                frequency = freq[group].mean()
                multiplicity = len(group)
                best_field = fields[:, group] @ coefficients[:, -1]
        rows.append((size, res, radius, ref, frequency, best_fraction, len(freq), multiplicity))
        if size == 9:
            energy = (eps * best_field**2).reshape(size, res, size, res).sum(axis=(1, 3))
            state = "clean" if radius == 0.275 else "defect"
            np.savez_compressed(DATA / f"full_{state}.npz", fraction=energy / energy.sum(),
                                ez=best_field.reshape(size * res, -1), central=best_fraction,
                                frequency=frequency, size=size, res=res, radius=radius)
    return rows


if __name__ == "__main__":
    rows = run(7, 16) + run(9, 16)
    with (DATA / "full_space_check.csv").open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["cells_per_side", "samples_per_cell", "rd_over_a", "bulk_M_frequency",
                         "selected_frequency", "central_cell_fraction", "in_window", "multiplicity"])
        writer.writerows(rows)
    print(rows)

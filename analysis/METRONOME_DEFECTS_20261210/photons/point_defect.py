"""Independent 2-D TM Maxwell solver for the cylindrical rods in Vaidya et al., Fig. 2."""
import csv
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

DATA = Path(__file__).resolve().parent / "data"


def operator(size, res):
    """Fourth-order -Laplacian with antiperiodic boundaries in both directions."""
    n = size * res
    idx = np.arange(n)
    one_dim = sparse.diags(np.full(n, 2.5), format="csr")
    for offset, weight in [(-2, 1/12), (-1, -4/3), (1, -4/3), (2, 1/12)]:
        shifted = idx + offset
        sign = np.where((shifted < 0) | (shifted >= n), -1, 1)
        one_dim += sparse.csr_matrix((weight * sign, (idx, shifted % n)), shape=(n, n))
    return res**2 * sparse.kronsum(one_dim, one_dim, format="csr")


def material(size, res, rdef):
    """Sample epsilon using the area fill fraction of each grid pixel."""
    n = size * res
    coord = (np.arange(n) + 0.5) / res - size / 2
    x, y = np.meshgrid(coord, coord)
    center = (abs(x) < 0.5) & (abs(y) < 0.5)
    radius = np.where(center, rdef, 0.275)
    dx, dy = x - np.rint(x), y - np.rint(y)
    fill = np.zeros_like(x)
    subs = 12
    offsets = ((np.arange(subs) + 0.5) / subs - 0.5) / res
    for sx in offsets:
        for sy in offsets:
            fill += (dx + sx)**2 + (dy + sy)**2 <= radius**2
    return (1 + 3 * fill / subs**2).ravel(), center.ravel()


def frequencies(eigenvalues):
    return np.sqrt(np.maximum(0, eigenvalues)) / (2 * np.pi)


def bulk_reference(res):
    """Bands 10 and 11 of the primitive cell at the bulk M point."""
    laplacian = operator(1, res)
    epsilon, _ = material(1, res, 0.275)
    v0 = np.random.default_rng(7).normal(size=len(epsilon))
    eigenvalues = eigsh(laplacian, k=14, M=sparse.diags(epsilon), sigma=0., v0=v0,
                        return_eigenvectors=False, tol=1e-10)
    nu = frequencies(np.sort(eigenvalues))
    assert abs(nu[9] - nu[10]) < 1e-8
    return nu[9]


def projector(n):
    """Orthonormal basis for fields invariant under the square's rotations/reflections."""
    coord = abs(2 * np.arange(n) + 1 - n)
    x, y = np.meshgrid(coord, coord)
    label = np.maximum(x, y) * n + np.minimum(x, y)
    _, group, counts = np.unique(label.ravel(), return_inverse=True, return_counts=True)
    return sparse.csr_matrix((1 / np.sqrt(counts[group]), (np.arange(n*n), group)),
                             shape=(n*n, len(counts)))


def run(size, res, radii, reference):
    laplacian = operator(size, res)
    basis = projector(size * res)
    reduced = (basis.T @ laplacian @ basis).tocsc()
    v0 = np.random.default_rng(2).normal(size=reduced.shape[0])
    rows = []
    for radius in radii:
        epsilon, center = material(size, res, radius)
        mass = np.asarray(basis.power(2).T @ epsilon).ravel()
        eigenvalues, vectors = eigsh(reduced, k=12, M=sparse.diags(mass, format="csc"),
                                     sigma=(2*np.pi*(reference + 1e-7))**2, v0=v0, tol=1e-10)
        fields = basis @ vectors
        energy = epsilon[:, None] * abs(fields)**2
        fractions = energy[center].sum(axis=0) / energy.sum(axis=0)
        nu = frequencies(eigenvalues)
        near = np.flatnonzero(abs(nu - reference) < 0.065)
        if not len(near):
            raise RuntimeError("No mode in the comparison window")
        j = near[np.argmax(fractions[near])]
        right = eigenvalues[j] * epsilon * fields[:, j]
        residual = np.linalg.norm(laplacian @ fields[:, j] - right) / np.linalg.norm(right)
        rows.append((size, res, radius, reference, nu[j], fractions[j], residual))
        if (radius, size, res) == (0.224, 9, 24):
            np.savez_compressed(DATA / "defect_field.npz", ez=fields[:, j].reshape(size*res, -1),
                                eps=epsilon.reshape(size*res, -1), size=size, res=res)
    return rows


if __name__ == "__main__":
    rows = []
    for res, sizes in [(16, [7, 9]), (24, [7, 9, 13]), (32, [7, 9])]:
        reference = bulk_reference(res)
        for size in sizes:
            rows.extend(run(size, res, [0.215, 0.224, 0.235, 0.275], reference))
    with (DATA / "point_defect.csv").open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(["cells_per_side", "samples_per_cell", "rd_over_a", "bulk_M_frequency",
                         "mode_frequency", "central_cell_fraction", "relative_residual"])
        writer.writerows(rows)
    print("Wrote", len(rows), "sector-resolved modes.")

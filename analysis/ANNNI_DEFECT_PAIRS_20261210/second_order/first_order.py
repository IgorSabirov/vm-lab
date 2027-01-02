"""Check the entire periodic pair band against direct spin flips."""
import csv
from pathlib import Path

import numpy as np

from audit import flip_operators


def band(length):
    k = 2 * np.pi * np.arange(length) / length
    q = 2 * np.pi * np.arange(1, length // 2) / length
    hopping = np.r_[abs(np.cos(k)), abs(np.sin(k))]
    return np.sort((4 * hopping[:, None] * np.cos(q)).ravel())


def main():
    output = Path(__file__).with_name("first_order.csv")
    with output.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("L", "dim", "directed_internal", "outgoing", "kernel", "edge", "max_spectrum_error"))
        for length in (8, 12, 16, 20, 24):
            w, _, labels = flip_operators(length, 1.04)
            _, counts = np.unique(labels[:, 1], return_counts=True)
            assert np.all(counts == 2 * length)
            energies = np.linalg.eigvalsh(w.toarray())
            discrepancy = np.max(abs(energies - band(length)))
            kernel = np.count_nonzero(abs(energies) < 1e-9)
            assert discrepancy < 1e-10 and kernel == 4 * (length - 2)
            assert len(energies) == length * (length - 2)
            writer.writerow((length, len(energies), w.nnz, length * len(energies) - w.nnz,
                             kernel, energies[-1], discrepancy))


if __name__ == "__main__":
    main()

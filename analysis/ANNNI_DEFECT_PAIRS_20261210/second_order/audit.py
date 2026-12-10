"""Second-order pair-sector perturbation theory of the periodic transverse ANNNI chain."""
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from formula import distance_matrix, kernel_spectrum


def windows(y, L):
    mask = (1 << L) - 1
    def right(x):
        return (x >> 1) | ((x & 1) << (L - 1))
    walls = y ^ right(y)
    neighbor = right(walls)
    return mask ^ (walls | neighbor), walls & neighbor


def states_and_labels(L):
    mask = (1 << L) - 1
    states = []
    labels = []
    # Bare configuration at x=0, r=L-2, sigma=+1.
    bare = sum(1 << i for i in range(1, L) if (i - 2) % 4 > 1)
    for r in range(2, L, 2):
        flipped = sum(1 << i for i in range(r + 2, L, 2))
        for inversion in (0, 1):
            y = bare ^ flipped ^ (mask * inversion)
            for x in range(L):
                w0, w1 = windows(y, L)
                assert w0 == 1 << ((x + r) % L) and w1 == 1 << x
                assert ((y >> x) & 1) == inversion
                states.append(y)
                labels.append((x, r, inversion))
                y = ((y << 1) & mask) | (y >> (L - 1))
    assert len(set(states)) == L * (L-2)
    return states, np.asarray(labels)


def flip_operators(L, kappa):
    states, labels = states_and_labels(L)
    ix = {y:i for i,y in enumerate(states)}
    outside = {}
    pair_edges, outer_edges = [], []
    for i, y in enumerate(states):
        for bit in range(L):
            z = y ^ (1 << bit)
            if z in ix:
                pair_edges.append((ix[z], i))
            else:
                j = outside.setdefault(z, len(outside))
                outer_edges.append((j, i))

    def incidence(edges, shape):
        rows, cols = zip(*edges)
        return coo_matrix((np.ones(len(rows)), (rows, cols)), shape=shape).tocsr()

    W = incidence(pair_edges,(len(states),len(states)))
    B = incidence(outer_edges,(len(outside),len(states)))
    channels = defaultdict(list)
    for y,j in outside.items():
        w0,w1 = windows(y,L)
        channels[w0.bit_count(),w1.bit_count()].append(j)
    terms = {}
    for (n0,n1), rows in sorted(channels.items()):
        C = B[rows]
        delta = 4*kappa - (2*kappa-1)*n0 - (2*kappa+1)*n1
        terms[n0,n1] = (C.T @ C) / delta
    return W, terms, labels


def sector(L, labels, m, eta):
    x, r, inv = labels.T
    weights = np.exp(2j*np.pi*m*x/L) * eta**inv / np.sqrt(2*L)
    U = np.zeros((len(labels),L//2-1),complex)
    U[np.arange(len(labels)),r//2-1] = weights
    return U


def evaluate(L, kappa, verbose=False):
    W, terms, labels = flip_operators(L, kappa)
    D = sum(terms.values())
    values = []
    matrix_error = 0.0
    formula_error = 0.0
    for eta in (1, -1):
        for m in range(L):
            U = sector(L, labels, m, eta)
            small = U.conj().T @ (W @ U)
            w, Z = np.linalg.eigh(small)
            Z = Z[:, np.abs(w)<1e-10]
            K = U @ Z
            E = np.linalg.eigvalsh(K.conj().T @ (D @ K))
            matrix_error = max(matrix_error, np.max(np.abs(
                U.conj().T @ (D @ U) - distance_matrix(L, kappa, m, eta))))
            formula_error = max(formula_error, np.max(np.abs(
                E - kernel_spectrum(L, kappa, m, eta))))
            if verbose and m<=L//2:
                print(f'm={m}, eta={eta}, coeffs={np.round(E,8)}')
            for j,v in enumerate(E):
                values.append((L, m, eta, j+1, v))
    w, Z = np.linalg.eigh(W.toarray())
    Z = Z[:, abs(w)<1e-10]
    full = np.linalg.eigvalsh(Z.T @ (D @ Z))
    err = np.max(np.abs(np.sort([row[-1] for row in values])-full))
    print('L', L,'channels',list(terms),'error',err,'unique',len(np.unique(full.round(8))),
          'positive',sum(full>1e-9),'zero',sum(abs(full)<1e-9),'negative',sum(full < -1e-9))
    print('max distance-matrix error', matrix_error, 'max kernel formula error',formula_error)
    assert max(err, matrix_error, formula_error) < 1e-10
    return values


if __name__ == '__main__':
    results = []
    for L in (12,16,20,24):
        results.extend(evaluate(L, 1.04, verbose=True))
    with (Path(__file__).parent/'spectrum.csv').open('w',newline='') as f:
        wr = csv.writer(f)
        wr.writerow(('L','momentum_index','spin_inversion','index_in_kernel_block','coefficient_of_h2'))
        wr.writerows(results)

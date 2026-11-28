"""Diagonal scalar heat kernel on the compact quotient, using periodized eigenfunctions."""
from collections import defaultdict
import json
from math import ceil, floor, pi, sqrt

import numpy as np
from scipy.fft import dst
from scipy.linalg import eigh

from spectrum import HERE, PERIOD, PHI, P_UNIT, fit, sine_blocks, strip_representatives


def point_weights(orbits, point, half_width, intervals):
    # Sine interpolation of an L2(dz)-normalized state from l2-normalized samples.
    u, v, z = point
    harmonics = np.arange(1, intervals)
    series = []
    for x, y in orbits:
        center = z + 0.5*np.log(abs(x/y))
        j = np.arange(ceil((-half_width-center)/PERIOD),
                      floor((half_width-center)/PERIOD) + 1)
        argument = (center+j*PERIOD+half_width) * pi/(2*half_width)
        phase = np.exp(1j*(x*np.exp(j*PERIOD)*u + y*np.exp(-j*PERIOD)*v))
        series.append(phase @ np.sin(np.outer(argument, harmonics)))
    return dst(np.array(series), type=1, axis=1)/sqrt(2*half_width*intervals)


def local_measures(b, length, spacing, cutoff, points):
    even, odd, potential, h = sine_blocks(b, length, spacing)
    intervals = round(2*length/h)
    reps = defaultdict(list)
    for n, x, y in strip_representatives(floor(cutoff/(2*P_UNIT))):
        reps[n].append((x, y))
    area_density = sqrt(5*b)
    measures = {name: [] for name in points}
    for n, orbits in reps.items():
        weights = [point_weights(orbits, pt, length, intervals) for pt in points.values()]
        for kinetic, sign in [(even, 1), (odd, -1)]:
            matrix = kinetic.copy()
            matrix[np.diag_indices_from(matrix)] += n*P_UNIT*potential
            energies, vectors = eigh(matrix, subset_by_value=(0, cutoff), check_finite=False)
            if not len(energies):
                continue
            for name, w in zip(points, weights):
                size = len(kinetic)
                projected = (w[:, :size] + sign*w[:, :-size-1:-1])/sqrt(2)
                amplitudes = projected @ vectors
                spectral_weights = (abs(amplitudes)**2).sum(axis=0)/area_density
                measures[name].extend(zip(energies, spectral_weights))
    max_k = floor(PERIOD*sqrt(b*cutoff)/(2*pi))
    for items in measures.values():
        for k in range(max_k + 1):
            e = (2*pi*k/PERIOD)**2/b
            if e < cutoff:
                items.append((e, (1 if k == 0 else 2)/(area_density*PERIOD)))
    return {name: np.array(items) for name, items in measures.items()}


def audit():
    design = json.loads((HERE/'DESIGN.json').read_text())
    base = design['baseline']
    u, v, z = (0.27, -0.19, 0.23)
    points = {'section': (0,0,0), 'marked': (u,v,z), 'mirror': (v,u,-z),
              'deck': (PHI**2*u, PHI**-2*v, z+PERIOD),
              'lattice': (u+PHI,v+1-PHI,z)}
    results = []
    for b in base['b']:
        measures = local_measures(b, base['half_width'], base['spacing_requested'],
                                  base['energy_cut'], points)
        times = design['primary_times']
        fits = {key: fit(rows, times, 2) for key, rows in measures.items()}
        for vals in fits.values():
            vals['leading_density'] = vals.pop('A0')
            vals.pop('shape')
        readings = {key: (np.exp(-0.10*rows[:,0]) @ rows[:,1]) for key,rows in measures.items()}
        symmetry_error = max(abs(np.array(fits[key]['heat_trace'])/
                                 fits['marked']['heat_trace']-1).max()
                             for key in ['mirror','deck','lattice'])
        assert symmetry_error < 1e-9
        assert all(abs(x['leading_density']-1) < 1e-4 and
                   abs(x['A2_over_A0']*(-3*b)-1) < 0.003 for x in fits.values())
        results.append({'b': b, 'points_uvz': points, 'fits': fits,
                        'max_relative_invariance_error': symmetry_error,
                        'diagonal_at_s_0.10': readings})
    return results


if __name__ == '__main__':
    print(json.dumps(audit(), indent=2, allow_nan=False))

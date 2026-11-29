"""Compact Sol scalar spectrum at the normalizations in REPORT.md."""
import json
from collections import Counter
from math import ceil, floor, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh

HERE = Path(__file__).resolve().parent
PHI = (1 + sqrt(5)) / 2
CONJ = 1 - PHI
PERIOD = 2 * log(PHI)
P_UNIT = 4 * pi**2 / 5


def ideal_counts(max_norm):
    counts = np.zeros(max_norm + 1, dtype=int)
    for divisor in range(1, max_norm + 1):
        character = (0, 1, -1, -1, 1)[divisor % 5]
        counts[divisor::divisor] += 4 * character
    return counts


def strip_representatives(max_norm):
    # x+y=2*pi*k1, 1<=|x|<phi^2, |y|<=P_UNIT*max_norm.
    k_bound = ceil((PHI**2 + P_UNIT * max_norm) / (2 * pi))
    for k1 in range(-k_bound, k_bound + 1):
        center = CONJ * k1
        radius = PHI**2 * sqrt(5) / (2 * pi)
        for k2 in range(ceil(center - radius), floor(center + radius) + 1):
            x = 2 * pi * (k2 - center) / sqrt(5)
            norm = abs(k1*k1 + k1*k2 - k2*k2)
            if 1 <= abs(x) < PHI**2 and 0 < norm <= max_norm:
                yield norm, x, 2*pi*k1 - x


def sine_blocks(b, half_width, spacing):
    # An odd number of intervals leaves two equal halves of interior nodes.
    intervals = 2 * ceil((2 * half_width / spacing - 1) / 2) + 1
    width = 2 * half_width
    step = width / intervals
    half = np.arange(1, (intervals + 1) // 2)
    kernel = np.fft.irfft((pi * np.arange(intervals + 1) / width)**2 / b,
                          n=2 * intervals)

    def kinetic(columns):
        return kernel[half[:, None] - columns] - kernel[half[:, None] + columns]

    left = kinetic(half)
    right = kinetic(intervals - half)
    return left + right, left - right, 2 * np.cosh(2 * (-half_width + step * half)), step


def levels(b, half_width, spacing, cutoff, counts):
    even, odd, potential, actual_step = sine_blocks(b, half_width, spacing)
    rows = []
    for norm, multiplicity in enumerate(counts):
        p = norm * P_UNIT
        if multiplicity == 0 or 2*p >= cutoff:
            continue
        for kinetic in (even, odd):
            matrix = kinetic.copy()
            matrix[np.diag_indices_from(matrix)] += p * potential
            values = eigvalsh(matrix, check_finite=False, driver='evd')
            rows.extend((float(value), int(multiplicity), norm) for value in values if value < cutoff)
    limit = floor(PERIOD * sqrt(b * cutoff) / (2 * pi))
    for k in range(limit + 1):
        value = (2*pi*k/PERIOD)**2 / b
        if value < cutoff:
            rows.append((value, 1 if k == 0 else 2, 0))
    return np.array(sorted(rows)), actual_step


def fit(rows, times, degree):
    # The fitter receives only weights, eigenvalues and heat times.
    values, weights = rows[:, 0], rows[:, 1]
    times = np.array(times)
    traces = np.exp(-np.outer(times, values)) @ weights
    scaled = (4*pi*times)**1.5 * traces
    coefficients = np.polynomial.Polynomial.fit(times, scaled, degree).convert().coef
    return {'degree': degree, 's': times.tolist(), 'heat_trace': traces.tolist(),
            'A0': coefficients[0], 'A2_over_A0': coefficients[1]/coefficients[0],
            'A4_over_A0_fit': coefficients[2]/coefficients[0],
            'shape': coefficients[1]/coefficients[0]**(1/3)}


def audit():
    design = json.loads((HERE/'DESIGN.json').read_text())
    base = design['baseline']
    maximum = floor(base['energy_cut']/(2*P_UNIT))
    counts = ideal_counts(maximum)
    enumerated = Counter(n for n, _, _ in strip_representatives(maximum))
    assert all(counts[n] == enumerated[n] for n in range(1, maximum + 1))
    primary = design['primary_times']
    report = {'orbit_norm_limit': maximum, 'orbit_counts': counts.tolist(), 'metrics': []}
    for b in base['b']:
        rows, step = levels(b, base['half_width'], base['spacing_requested'], base['energy_cut'], counts)
        positive = rows[rows[:, 0] > 0]
        results = {'b': b, 'step': step, 'positive_ground': positive[0].tolist(),
                   'first_positive_levels': positive[:5].tolist(),
                   'mode_count': int(rows[:, 1].sum()), 'used_orbits': int(counts.sum()),
                   'fit': fit(rows, primary, 2), 'controls': {}}
        controls = results['controls']
        for name, selection in {
            'lambda_4500': rows[:, 0] < 4500, 'lambda_3000': rows[:, 0] < 3000,
            'lambda_1200': rows[:, 0] < 1200, 'P_400': rows[:, 2]*P_UNIT <= 400,
            'no_base': rows[:, 2] > 0}.items():
            controls[name] = fit(rows[selection], primary, 2)
        for degree, window, label in [
            (3, primary, 'cubic'), (2, [0.007,0.008,0.009,0.010,0.011,0.012,0.013], 'shifted'),
            (2, [0.02,0.025,0.03,0.035,0.04,0.05], 'late')]:
            controls[label] = fit(rows, window, degree)
        for label, width, spacing in [('h_024',5,0.024),('h_040',5,0.040),('L_4',4,0.016)]:
            other, actual = levels(b, width, spacing, base['energy_cut'], counts)
            controls[label] = dict(fit(other, primary, 2), actual_step=actual,
                                   mode_count=int(other[:, 1].sum()))
        # Geometry enters only for the post-fit comparison.
        volume = sqrt(5*b)*PERIOD
        target = -1/(3*b)
        results['comparison'] = {
            'V': volume, 'R_over_6': target, 'A4_over_A0': 1/(10*b*b),
            'shape': target * volume**(2/3), 'lambda1_V23': positive[0,0]*volume**(2/3),
            'A0_relative_error': abs(results['fit']['A0']/volume-1),
            'ratio_relative_error': abs(results['fit']['A2_over_A0']/target-1)}
        gates = design['finite_test']
        assert results['comparison']['A0_relative_error'] < gates['relative_intercept_error_max']
        assert results['comparison']['ratio_relative_error'] < gates['relative_slope_ratio_error_max']
        report['metrics'].append(results)
    return report


if __name__ == '__main__':
    print(json.dumps(audit(), indent=2, allow_nan=False))

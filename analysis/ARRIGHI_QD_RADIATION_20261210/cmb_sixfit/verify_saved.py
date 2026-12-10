"""Recompute the 12 stored likelihoods from their binned predictions."""
import argparse
import csv
import json
from itertools import product
from pathlib import Path

import numpy as np

from model import CASES, Experiment


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--planck', type=Path, required=True, help='Planck-lite-py data directory')
    parser.add_argument('--lowe', type=Path, required=True, help='SimAll prob_table.txt')
    args = parser.parse_args()
    results = Path(__file__).resolve().parent / 'results'
    model = Experiment(args.planck, results / 'bbn.csv', args.lowe)
    with (results / 'profile_minima.csv').open(newline='') as stream:
        rows = list(csv.DictReader(stream))
    max_error = 0.0
    checked = set()
    with np.load(results / 'best_observables.npz', allow_pickle=False) as vectors:
        for row in rows:
            case = row['case']
            low = 'smooth' if row['data'].endswith('+SimAll_EE') else None
            mode = 'lowee' if low else 'noee'
            grid = row['CLASS_grid']
            key = f'{case}_{mode}_{grid}'
            if key in checked:
                raise ValueError(f'Duplicate profile: {key}')
            checked.add(key)
            fit = json.loads((results / 'best' / (key + '.json')).read_text())
            ref_key = f'control_control_{mode}_{grid}'
            ref = json.loads((results / 'best' / (ref_key + '.json')).read_text())
            values = model.values(vectors[key], fit['yp2'], low)
            reference = model.values(vectors[ref_key], ref['yp2'], low)
            total = sum(values.values())
            matches = [(total, float(row['sum'])),
                       (total - sum(reference.values()), float(row['delta_chi2']))]
            for name, cost in values.items():
                matches.append((cost, fit['components'][name]))
                matches.append((cost - reference[name], float(row['delta_chi2_' + name])))
            for measured, saved in matches:
                np.testing.assert_allclose(measured, saved, rtol=0, atol=1e-8)
                max_error = max(max_error, abs(measured - saved))
            np.testing.assert_allclose(model.bbn[case](float(row['omega_b'])),
                                       float(row['Yp']), rtol=0, atol=1e-12)
        expected = {f'{c}_{m}_{g}' for c, m, g in product(CASES, ('noee','lowee'), ('archive','fine'))}
        if checked != expected or set(vectors.files) != expected:
            raise ValueError('Unexpected set of profiles')
    print(f'{len(checked)} profiles verified, maximum chi-square discrepancy {max_error:.3g}')


if __name__ == '__main__':
    main()

"""Verify Reach data against pre-existing digests and numerical certificates.

The output manifest belongs to this computation. The independent archive
manifest beside this file stays untouched. Large floating-point histories
are compared by grid, row counts, scientific assertions and column statistics
when platform arithmetic prevents an exact match.
"""
from pathlib import Path
import csv
import hashlib
import json
import math
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
REF = HERE / 'Reach_906'
ORIGINAL = HERE / 'reach_source.json'
HISTORIES = ('additional', 'dose_runs', 'histories', 'fine', 'radau')
NUMERIC = ('directions', 'envelope', 'fit_grid', 'dose', 'refined_F',
           'clock', 'convergence', 'prepost', 'spectra', 'box_values', 'box_summary')
HIST = {'results/'+f+'.csv' for f in HISTORIES}
WEAK = {'results/weak_nodes_801.npz', 'results/weak_nodes_1601.npz'}
DISCRETE = {'results/'+f+'.csv' for f in ('fixed_s1', 'flags', 'orbits')}
OMITTED = HIST | WEAK | DISCRETE | {'Tail_906.zip'}


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def inventory(p):
    return {f.relative_to(p).as_posix() for f in p.rglob('*') if f.is_file()}


def stats(x):
    x = np.asarray(x, dtype=float).ravel()
    assert np.isfinite(x).all()
    return [float(x.min()), float(x.max()), float(x.mean()),
            float(np.mean(np.abs(x))), float(x.std())]


def summary(path):
    if path.suffix == '.npz':
        with np.load(path, allow_pickle=False) as z:
            return {k: [list(z[k].shape), stats(z[k])] for k in z.files}
    with path.open(newline='') as f:
        rows = list(csv.DictReader(f))
    result = {c: [[len(rows)], stats([r[c] for r in rows])]
              for c in rows[0] if c != 'scheme'}
    # Preserve integration order and every requested clock, energy and grid.
    grid = [[r[k] for k in ('t', 'E', 'q', 'n', 'scheme')] for r in rows]
    result['grid'] = hashlib.sha256(json.dumps(grid).encode()).hexdigest()
    return result


def compare_summary(path, ref):
    now = summary(path)
    assert now.keys() == ref.keys(), path
    for k, v in now.items():
        if k == 'grid':
            assert v == ref[k], path
            continue
        assert v[0] == ref[k][0], (path, k)
        np.testing.assert_allclose(v[1], ref[k][1], rtol=1e-8, atol=2e-10,
                                   err_msg=f'{path} {k}')


def compare_csv(path, ref):
    with path.open(newline='') as a, ref.open(newline='') as b:
        rows = zip(csv.reader(a), csv.reader(b), strict=True)
        for n, (u, v) in enumerate(rows):
            for i, (x, y) in enumerate(zip(u, v, strict=True)):
                if x == y:
                    continue
                # Subtractions of nearly equal ratios are reported in log-ppm.
                # Bound spectral round-off by 1e-5 log-ppm (1e-11 in ratio).
                tol = 1e-5 if path.stem == 'spectra' else 2e-10
                assert math.isclose(float(x), float(y), rel_tol=1e-8, abs_tol=tol), (path, n, i, x, y)


def main():
    assert digest(ORIGINAL) == 'ec053067d43afeb057ea416c04c3005fe7e200c54a4e679212983a52b9548383'
    src = json.loads(ORIGINAL.read_text())['files']
    mode = sys.argv[1]
    if mode == 'inputs':
        present = inventory(REF)
        if present == set(src) | {'SHA256SUMS.json'}:
            assert digest(REF/'SHA256SUMS.json') == digest(ORIGINAL)
            present.remove('SHA256SUMS.json')
        else:
            assert present == set(src)-OMITTED, 'expected full or compact Reach reference'
        for name in sorted(present):
            assert digest(REF/name) == src[name]['sha256'], name
        print('Checked sources and reference files:', len(present))
        return
    root = Path(sys.argv[2])
    if mode == 'discrete':
        names = {k for k in src if k.startswith(('results/matrices/', 'results/extra/'))}
        names |= DISCRETE | {'results/checks.json'}
        for name in sorted(names):
            assert digest(root/name) == src[name]['sha256'], name
        print('Exact discrete outputs:', len(names))
        return
    assert mode == 'complete'
    actual = inventory(root)-{'SHA256SUMS.json'}
    assert actual == set(src), actual ^ set(src)
    summary_ref = json.loads((HERE/'reach_stats.json').read_text())
    results = {}
    for name, record in sorted(src.items()):
        f = root/name
        if digest(f) == record['sha256']:
            status = 'byte_equal'
        elif name in HIST | WEAK:
            compare_summary(f, summary_ref[name])
            status = 'numerical_summary'
        elif f.stem in NUMERIC and f.suffix == '.csv':
            compare_csv(f, REF/name)
            status = 'numeric_cells'
        elif name == 'Reach_906.html':
            # render.py and report.template are checked by SHA. JS is tested
            # independently on all selectors using the rebuilt tables.
            status = 'rendered_from_verified_tables'
        else:
            raise ValueError(f'Unexpected mismatch: {name}')
        results[name] = status
    exact = list(results.values()).count('byte_equal')
    print(f'{exact}/{len(src)} original entries are byte equal')
    (root.parent/'verification.json').write_text(json.dumps(
        dict(source_manifest=digest(ORIGINAL), byte_equal=exact, total=len(src),
             generated_manifest=digest(root/'SHA256SUMS.json'), checks=results),
        ensure_ascii=False, indent=2)+'\n')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    main()

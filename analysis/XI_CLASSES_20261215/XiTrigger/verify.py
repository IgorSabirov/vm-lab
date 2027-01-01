"""Reproduce the two-rule census and match every shared seed with XiReturn."""
import csv
import subprocess
import sys
from math import comb
from pathlib import Path

from Xi_trigger import classify

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / 'XiReturn' / 'runs' / 'primary'


def seed(n, i, j):
    # XiReturn uses (layer, site, direction). XiTrigger packs sites in masks.
    x = [0] * 4
    for bit in (i, j):
        layer, offset = divmod(bit, 2*n)
        site, direction = divmod(offset, 2)
        x[2*layer + direction] |= 1 << site
    return tuple(x)


def main():
    if not __debug__:
        sys.exit("Run without -O.")
    actual = subprocess.check_output([sys.executable, '-B', str(HERE / 'Xi_trigger.py')])
    assert actual == (HERE / 'Xi_trigger.csv').read_bytes(), 'Xi_trigger.csv changed'
    with (HERE / 'Xi_trigger.csv').open() as f:
        results = {int(row['n']): row for row in csv.DictReader(f)}
    assert sorted(results) == list(range(4, 33, 2))
    sizes = range(4, 17, 2)
    with (OLD / 'counts.csv').open() as f:
        totals = list(csv.DictReader(f))
    assert sorted(int(row['n']) for row in totals) == list(sizes)
    for row in totals:
        new = results[int(row['n'])]
        for old_key, new_key in [('pairs', 'pairs'), ('normal', 'latched_fixed'),
                                 ('clear', 'instant_fixed'), ('first_G', 'instant_erased'),
                                 ('first_E', 'instant_fixed')]:
            assert row[old_key] == new[new_key], (row, old_key)
    seen = set()
    with (OLD / 'pairs.csv').open() as f:
        for record in csv.DictReader(f):
            n, i, j = (int(record[k]) for k in ('n', 'i', 'j'))
            assert n in sizes and 0 <= i < j < 4*n
            assert (n, i, j) not in seen
            seen.add((n, i, j))
            x = seed(n, i, j)
            for latch, col in [(False, 'active_clear'), (True, 'active_normal')]:
                outcome, _, valid = classify(x, n, latch)
                assert valid and int(outcome == 'fixed') == int(record[col]), (n, i, j, col)
                if not latch:
                    assert record['layer'] == {'erased':'G', 'fixed':'E', 'cycle':'-'}[outcome]
    assert len(seen) == sum(comb(4*n, 2) for n in sizes) == 6356
    print('PASS: identical CSV, 7 shared sizes, 6356 seed pairs, 12712 outcome comparisons')


if __name__ == '__main__':
    main()

"""Reproduce the original package and compare both implementations at all 96 cuts."""
import argparse
import csv
from fractions import Fraction
import io
import json
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True

from D24 import verify
from D24.raw import arrighi_open_escape as original

BASE = Path(__file__).resolve().parent


def export_cuts(results):
    records = []
    asymmetries = []
    for group in results['classes']:
        subtotal = []
        for cut, word in enumerate(verify.all_cuts(group['word'])):
            left, right, start, period = verify.run(word)
            other, _ = original.simulate(tuple(map(int, word)))
            assert (left, right, start, period) == (
                other['left_steps'], other['right_steps'], other['cycle_start'], other['period'])
            p, q = verify.pq(word)
            subtotal.append(dict(
                group=group['name'], cut=cut, word=word, p=p, q=q,
                closed_radiation_t4=verify.run(word, ring=True)[4],
                left=len(left), right=len(right), total=len(left) + len(right),
                through_t31=sum(t <= 31 for t in left + right),
                cycle_start=start, period=period,
                left_steps=json.dumps(left), right_steps=json.dumps(right)))
        for key in ('left', 'right', 'total'):
            assert sum(row[key] for row in subtotal) == group[key]
        assert sum(row['through_t31'] for row in subtotal) == 49
        assert all((r['p'], r['q'], r['closed_radiation_t4']) ==
                   (group['p'], group['q'], group['Nrad4']) for r in subtotal)
        asymmetries.append(Fraction(group['left'] - group['right'], group['total']))
        records.extend(subtotal)
    assert len(records) == len({r['word'] for r in records}) == 96
    def span(values):
        return max(values) - min(values)
    groups = results['classes']
    assert span([r['Nrad4'] for r in groups]) == 2
    assert span([r['total'] for r in groups]) == 4
    assert span([r['left'] - r['right'] for r in groups]) == 28
    assert span(asymmetries) == Fraction(7, 19)
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=records[0].keys(), lineterminator='\n')
    writer.writeheader()
    writer.writerows(records)
    return buf.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--csv', action='store_true', help='Print regenerated CSV instead of comparing it')
    args = parser.parse_args()
    subprocess.run([sys.executable, '-B', 'check_manifest.py', 'verify', '.'],
                   cwd=BASE / 'D24', check=True, stdout=sys.stderr)
    results = verify.verify()
    assert results == json.loads((BASE / 'D24/results.json').read_text(encoding='utf-8'))
    data = export_cuts(results)
    if args.csv:
        sys.stdout.buffer.write(data.encode('ascii'))
    else:
        assert data == (BASE / 'cuts96.csv').read_text(encoding='ascii')
        print('PASS: 4096 candidates, 96 words, 4 cyclic classes, 96/96 matching open QD runs')
        print('PASS: 16 BH1 blocks, Walsh coefficient 9/64, contrast 3/32, counterexample 57')
        print('PASS: spans 2, 4, 28, 7/19 and all rows of cuts96.csv')


if __name__ == '__main__':
    main()

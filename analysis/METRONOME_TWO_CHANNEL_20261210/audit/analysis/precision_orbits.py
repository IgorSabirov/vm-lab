"""Refine full-space Floquet multipliers on selected branches with resolved escapement."""
import csv
from concurrent.futures import ThreadPoolExecutor
from floquet import np, prepare, shoot, scale, out

def test(case):
    rad, zero, mask = case
    r = rad / 1000
    state, period, *_ = prepare(r, .001, zero)
    guess = np.r_[state / scale, period]
    rows = []
    for n in (2400, 9600, 19200):
        guess, row = shoot(guess, r, n, mask, zero)
        rows.append(dict(branch='zero' if zero else 'splay', **row))
    return rows

if __name__ == '__main__':
    cases = [(70, False, 0), (70, True, 0), (85, False, 0), (85, True, 0),
             (310, False, 0), (310, True, 0),
             (480, True, 4), (480, True, 3), (480, True, 0)]
    with ThreadPoolExecutor(4) as pool, (out/'precision_orbits.csv').open('w') as f:
        writer = None
        for rows in pool.map(test, cases):
            if writer is None:
                writer = csv.DictWriter(f, fieldnames=rows[0]); writer.writeheader()
            writer.writerows(rows); f.flush()

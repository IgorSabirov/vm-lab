"""Python >=3.10, standard library. Run python3 Xi_trigger.py > Xi_trigger.csv
Exhaust all two-sign seeds on even rings. No imported model or fitted cut-off.
Coordinates in each mask word are indexed by site. A set bit means a sign
opposite to the background sign for that direction. Mask order: G+, G-, E+, E-.
"""
import csv
import sys
from itertools import combinations
from math import comb
from collections import Counter

ZERO = (0, 0, 0, 0)


def detector(x):
    a, b, c, d = x
    return (a & b & ~(c | d)) | (c & d & ~(a | b))


def move(x, switches, n):
    a, b, c, d = x
    right = ((c << 1) & ((1 << n) - 1)) | (c >> (n - 1))
    left = (d >> 1) | ((d & 1) << (n - 1))
    # Swapping channels reverses the reference sign of each transported entry.
    return (right, left, (a & ~switches) | (~b & switches),
            (b & ~switches) | (~a & switches))


def direct(x, switches, n):
    """Independent literal signs, local comparisons and transport."""
    g, e = [], []
    for rows, block in ((g, 0), (e, 2)):
        for i in range(n):
            rows.append([s * (-1 if (x[block+j] >> i) & 1 else 1)
                         for j, s in enumerate((1, -1))])
    c = 0
    for i in range(n):
        if g[i][0] != g[i][1] and g[i] == e[i][::-1]:
            c |= 1 << i
    out = [0] * 4
    for i in range(n):
        for j, s in enumerate((1, -1)):
            if e[i][j] != s:
                out[j] |= 1 << ((i+s) % n)
            if g[i][j ^ ((switches >> i) & 1)] != s:
                out[2+j] |= 1 << i
    return c, tuple(out)


def classify(start, n, latch):
    seen = set()
    x, old = start, 0
    while True:
        c = detector(x)
        use = (old | c) if latch else c
        key = x, use
        if key in seen:
            return 'cycle', len(seen), len(seen) > 0 and not use
        seen.add(key)
        y = move(x, use, n)
        if n <= 8:
            assert direct(x, use, n) == (c, y)
        if y == x:
            if x == ZERO:
                assert not use
                return 'erased', len(seen)-1, True
            assert use == c and c.bit_count() == 2
            assert (c >> (n//2)) == (c & ((1 << (n//2))-1))
            assert sum(a.bit_count() for a in x) == 2*n
            return 'fixed', len(seen)-1, True
        x, old = y, use


def ring(n):
    assert n >= 4 and n % 2 == 0
    totals = Counter()
    assert move(ZERO, detector(ZERO), n) == ZERO
    for i, j in combinations(range(4*n), 2):
        bits = (1 << i) | (1 << j)
        start = tuple((bits >> (k*n)) & ((1 << n)-1) for k in range(4))
        meets = i//(2*n) == j//(2*n) and i//n != j//n and (i-j)%2 == 0
        out_pair = i//n == 2 and j-i == n
        for latch in (False, True):
            result, t, ok = classify(start, n, latch)
            expected = ('cycle' if not meets else
                        'fixed' if latch or out_pair else 'erased')
            assert result == expected and ok, (n, i, j, latch, result)
            if out_pair:
                assert t == n-1
            if i//n == 0 and j-i == n and not latch:
                assert t == 1
            totals[latch, result] += 1
    assert totals[True,'fixed'] == n*n
    assert totals[False,'fixed'] == n
    assert totals[False,'erased'] == n*n-n
    assert totals[True,'cycle'] == totals[False,'cycle'] == comb(4*n,2)-n*n
    return [n, comb(4*n,2), totals[True,'fixed'], totals[False,'fixed'],
            totals[False,'erased'], totals[False,'cycle']]


if __name__ == '__main__':
    if not __debug__:
        sys.exit('Run without -O so all comparisons are checked.')
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(['n','pairs','latched_fixed','instant_fixed',
                     'instant_erased','cycling_either_rule'])
    count = 0
    for size in range(4, 33, 2):
        row = ring(size)
        writer.writerow(row)
        count += row[1]
    print('PASS:', count, 'pairs, both rules', file=sys.stderr)

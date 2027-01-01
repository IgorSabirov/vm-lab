"""All additive nearest-neighbour charges. Python 3.10+, standard library."""
from collections import Counter
import itertools as it
import json
import math

if not __debug__:
    raise RuntimeError('Assertions required')


def cat(x):
    return int(x & 3 == 3)


cycles = [(2, 1, 9, 6), (10, 5, 13, 14)]
hit = {(cycle[i], a): cycle[(i+a) % 4]
       for cycle in cycles for i in range(4) for a in (-1, 1)}


def D(w):
    return tuple(hit.get((x, cat(w[i-1]) - cat(w[(i+1) % len(w)])), x)
                 for i, x in enumerate(w))


def Q(w):
    return tuple((x & 10) | (y & 5) for x, y in zip(w, w[1:]+w[:1]))


def F(w):
    return Q(D(w))


def density_codes(w):
    # Gauge fix f(x,0)=0 for x!=0, using a telescoping difference.
    return [16*x+y for x, y in zip(w, w[1:]+w[:1]) if y or not x]


def equations(ops):
    for n in (1, 2, 3):
        for w in it.product(range(16), repeat=n):
            if w != min(w[i:]+w[:i] for i in range(n)):
                continue
            for op in ops:
                row = Counter(density_codes(w))
                row.subtract(density_codes(op(w)))
                yield {k: v for k, v in row.items() if v}


def smith(ops, last, expected):
    # Unit pivots give integral row equivalences. The remaining rows are
    # integer multiples of f(0,1)-f(0,2). Their gcd gives the final relation.
    pivots = {}
    pending = list(equations(ops))
    total = len(pending)
    passes = []
    rem = Counter()
    while pending:
        again = []
        for row in pending:
            for p, r in pivots.items():
                if p not in row:
                    continue
                q = row[p]
                for k, v in r.items():
                    y = row.get(k, 0) - q*v
                    if y:
                        row[k] = y
                    else:
                        row.pop(k, None)
            if not row:
                continue
            unit = next((k for k in sorted(row) if k not in last and abs(row[k]) == 1), None)
            if unit is not None:
                pivots[unit] = {k: v*row[unit] for k, v in row.items()}
            elif row.keys() <= last:
                assert set(row) == {1, 2} and row[1] == -row[2]
                rem[abs(row[1])] += 1
            else:
                again.append(row)
        assert len(again) < len(pending)
        passes.append({'unit_pivots': len(pivots), 'retry': len(again)})
        pending = again
    assert set(pivots) | last == {i for i in range(256) if i == 0 or i % 16}
    g = math.gcd(*rem)
    assert g == expected
    return dict(raw_rows=total, passes=passes, diagonal_ones=len(pivots)+int(g == 1),
                diagonal_twos=int(g == 2), nullity_Q=len(last)-1,
                nullity_F2=len(last)-int(g == 1),
                remaining_keys=['%02X' % k for k in sorted(last)],
                remaining_abs_coeffs=dict(sorted(rem.items())), gcd=g)


def counts(w):
    m = sum((x & 3).bit_count() for x in w)
    r = sum((x >> 2).bit_count() for x in w)
    h = sum((x & (x >> 2) & 3).bit_count() for x in w)
    c = sum(cat(x)*((y >> 1) & 1)+cat(y)*(x & 1) for x, y in zip(w, w[1:]+w[:1]))
    return m, c, r, h


def lift(w):
    return sum(bool(x & 5)+cat(x)*((y >> 1) & 1) for x, y in zip(w, w[1:]+w[:1]))


def parity(w):
    return lift(w) % 2


def check():
    rows = {}
    for n in range(1, 5):
        histogram = Counter()
        for w in it.product(range(16), repeat=n):
            z = D(w)
            y = Q(z)
            leak = sum(2 * (int((x, d) in [(2, 6), (10, 14)]) -
                            int((x, d) in [(6, 2), (14, 10)]))
                       for x, d in zip(w, z))
            assert lift(y) - lift(w) == leak and parity(w) == parity(y)
            assert parity(w) == parity(tuple(x & ~((x & 3) << 2) for x in w))
            m, c, r, h = counts(w)
            j, a, b, k = counts(y)
            assert (m, h, c-r) == (j, k, a-b)
            histogram[leak] += 1
        rows[n] = dict(sorted(histogram.items()))
    return rows


if __name__ == '__main__':
    data = dict(F=smith([F], {0, 1, 2, 8, 10}, 2),
                D_and_Q=smith([D, Q], {0, 1, 2, 10}, 1),
                integer_lift_changes=check())
    print(json.dumps(data, indent=2))

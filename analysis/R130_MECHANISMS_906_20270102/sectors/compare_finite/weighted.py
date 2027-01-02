"""Conserved upper-sector coefficients on rings of size 2 through 6.

Run python3 -B weighted.py [directory_with_N6_csv]
No external polynomial library. Input and output use m (upper A) as rows.
"""
from collections import Counter
import csv
from itertools import product
from math import comb, isqrt
from pathlib import Path
import sys
from seam import expansions, periodic, step_edge, MERGE, SPLIT, symbol

HERE = Path(__file__).resolve().parent


def weighted(c, n, r):
    # For overlaps, count once per ring site. An incompatible word has
    # no periodic realization. The unconstrained sites have 16*r choices.
    fixed = Counter()
    for w, z in c.items():
        if len(w) > n and not periodic(w, n):
            continue
        v = w[:n]
        a = sum(bool(x % 4) for x, y in v)
        b = sum(bool(y % 4) for x, y in v)
        fixed[a, b, n-len(v)] += z
    out = Counter()
    for (a, b, d), z in fixed.items():
        for i, j in product(range(d + 1), repeat=2):
            out[a+i, b+j] += z * r**d * comb(d, i)*comb(d, j) * 3**(i+j)
    return out


def sectors(r):
    h = 4*isqrt(r)
    assert h*h == 16*r
    cells = list(product(range(h), repeat=2))
    sums = {}
    for law, s in product('SG', (1, -1)):
        words = expansions(cells, law, s)
        for n in range(2, 7):
            a, b, c, d = [weighted(w, n, r) for w in words]
            # Counter addition drops non-positive entries. Use update instead.
            a.update(b)
            c.update(d)
            sums[law, s, n] = a, c
    for n in range(2, 7):
        assert sums['S', 1, n] == sums['S', -1, n]
        pos, neg = sums['G', -1, n]
        p0, n0 = sums['G', 1, n]
        gap = Counter(pos)
        gap.subtract(neg)
        gap.subtract(p0)
        gap.update(n0)
        yield n, gap


def direct(n, r):
    # Literal periodic rewrites on the slice just before the first I.
    h = 4*isqrt(r)
    cells = list(product(range(h), repeat=2))
    names = {symbol(d): format(d, 'X') for d in range(16)}
    gap = Counter()
    for w in product(cells, repeat=n):
        m = sum(bool(a % 4) for a, b in w)
        k = sum(bool(b % 4) for a, b in w)
        u = []
        for j, v in enumerate(w):
            p = (v, w[(j+1) % n])
            if p in MERGE:
                u.append(MERGE[p])
            elif (w[j-1], v) not in MERGE:
                u.extend(SPLIT.get(v, (v,)))
        hits = []
        for s in (1, -1):
            v = [step_edge(a, b, 'G', s) for a, b in zip(u, u[1:] + u[:1])]
            hits.append(sum((a in SPLIT) - ((a,b) in MERGE) for a, b in zip(v, v[1:] + v[:1])))
        d = hits[1] - hits[0]
        if (n, r, m, k) == (2, 1, 1, 1) and d and names[w[0]] < names[w[1]]:
            print('nonzero orbit', ''.join(names[v] for v in w), 'd2+,d2-,gap', *hits, d)
        gap[m, k] += d
    return gap


def next_gap(n, prev, r):
    # W_n - Q W_{n-1}, in coefficients of x^m y^k.
    p = isqrt(r)
    q = {(0,0):r, (0,1):3*r, (1,0):3*r, (1,1):9*r}
    h = {(0,0):r-2*p, (0,1):3*(r-p), (1,0):3*(r-p), (1,1):9*r}
    ans = Counter()
    for (i,j), u in prev.items():
        for (a,b), v in q.items():
            ans[i+a,j+b] += u*v
    if n == 2:
        for (i,j), u in q.items():
            ans[i+1,j+1] += u
        ans[1,1] -= 2
        ans[2,2] -= 1
    elif n in (3, 4, 5):
        for (i,j), u in h.items():
            ans[i+2,j+2] += {3:1, 4:-2, 5:1}[n]*u
        ans[1,1] += int(n == 3)
        ans[2,2] += {3:2, 4:-1, 5:0}[n]
        ans[3,3] += {3:-1, 4:3, 5:-3}[n]
    elif n == 6:
        ans[3,3] += 1
    return ans


def run(r, reference):
    prior = Counter()
    for n, gap in sectors(r):
        assert gap == next_gap(n, prior, r)
        prior = gap
        path = HERE / f'N{n}_r{r}.csv'
        data = [['m/k', *range(n+1)]] + [[i, *(gap[i,j] for j in range(n+1))] for i in range(n+1)]
        with path.open('w', newline='') as f:
            csv.writer(f).writerows(data)
        if reference is not None and n == 6:
            with (reference / path.name).open(newline='') as f:
                assert list(csv.reader(f)) == [list(map(str, row)) for row in data]
            print(path.name, 'all entries match reference')
        if (16*r)**n <= 65536:
            actual = direct(n, r)
            assert all(actual[i,j] == n*gap[i,j] for i,j in product(range(n+1), repeat=2))
            print('direct check', (16*r)**n, 'rings OK')
        profile = Counter()
        outliers = []
        for i, j in product(range(n+1), repeat=2):
            z = gap[i, j]
            assert gap[i, j] == gap[j, i]
            sign = (z > 0) - (z < 0)
            profile[sign] += 1
            if sign != int(i > 0 and j > 0 and (r > 1 or i+j >= 4)):
                outliers.append((i, j, z))
        print('r', r, 'n', n, 'sum', sum(gap.values()), 'pos/zero/neg', *(profile[k] for k in (1, 0, -1)), 'exceptions', outliers)


if __name__ == '__main__':
    for r in (1, 16):
        run(r, Path(sys.argv[1]) if len(sys.argv) > 1 else None)

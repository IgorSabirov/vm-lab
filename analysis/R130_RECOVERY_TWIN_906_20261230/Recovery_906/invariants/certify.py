#!/usr/bin/env python3
"""Exact lower bounds on the two ranks by nonsingular minors over a prime field."""
from itertools import product
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "inputs/ring/source"))
import dense

P = 65537
dense.law = "G"


def forward(x):
    """Masks only, on an oriented cycle. Check against the tagged Gen_906 source."""
    pairs = {(1, 2): 3, (8, 4): 12}
    singles = {3: [1, 2], 12: [8, 4]}
    if (x[-1], x[0]) in pairs:
        x = x[-1:] + x[:-1]
    z = []
    i = 0
    while i < len(x):
        if x[i:i+2] in pairs:
            z.append(pairs[x[i:i+2]])
            i += 2
        else:
            z.extend(singles.get(x[i], [x[i]]))
            i += 1
    y = []
    for m, n in zip(z, z[1:] + z[:1]):
        a = (n & 1) + 2 * bool(n & 4)
        b = bool(m & 2) + 2 * bool(m & 8)
        c = (0, 2, 3, 1) if a and b else (0, 2, 1, 3)
        bits = (0, 1, 4, 5)
        y.append(bits[c[a]] + 2 * bits[c[b]])
    return tuple(y)


def cyclic(w):
    return min(w[i:] + w[:i] for i in range(len(w)))


def delta(x, y, d):
    row = {}
    for w, s in [(x, -1), (y, 1)]:
        for m, n in zip(w, w[1:] + w[:1]):
            j = m if d == 1 else m * 16 + n
            row[j] = (row.get(j, 0) + s) % P
    return {k: v for k, v in row.items() if v}


def new_pivot(r, base):
    while r:
        j = min(r)
        a = r[j]
        if j not in base:
            u = pow(a, -1, P)
            base[j] = {k: (v*u) % P for k, v in r.items()}
            return j, a
        for k, v in base[j].items():
            h = (r.get(k, 0) - a*v) % P
            if h:
                r[k] = h
            else:
                r.pop(k, None)


def flows(w):
    return tuple(sum(bool(x & mask) for x in w) for mask in (5, 10))


def certificate(d, count):
    goal = {1: 14, 2: 239}[d]
    base = {}
    rows = []
    det = 1
    for x in product(range(16), repeat=5):
        if flows(x) != (count, count):
            continue
        y = forward(x)
        assert flows(x) == flows(y)
        r = new_pivot(delta(x, y, d), base)
        if r is None:
            continue
        word = ''.join(format(m, 'X') for m in x)
        _, gy = dense.step(dense.parse(word), 1)
        _, gx = dense.step(gy, -1)
        assert cyclic(y) == cyclic(tuple(t[0] for t in gy))
        assert cyclic(x) == cyclic(tuple(t[0] for t in gx))
        j, value = r
        rows.append([word, j, value])
        det = det * value % P
        if len(base) == goal:
            break
    assert len(base) == goal and det != 0
    return dict(length=5, p=count, q=count, range=d, rank=goal,
                columns=16**d, det_mod_prime=det, rows=rows)


if __name__ == "__main__":
    assert __debug__ and all(P % n for n in range(2, 257))
    print(json.dumps(dict(prime=P, certificates=[
        certificate(d, count) for count in (2, 3) for d in (1, 2)
    ]), separators=(',', ':')))

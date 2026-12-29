#!/usr/bin/env python3
"""Exact labelled mask check. Run python3 covers.py > covers.csv.
Every comparison is integer and exhaustive over all carriers of each chosen word.
Example rows for A0 go to stdout. Summary counts go to stderr.
"""
from collections import defaultdict
from csv import writer
from math import isqrt
import sys


def parse(word):
    a = b = 0
    out = []
    for c in word:
        m = int(c, 16)
        out.append((m, a if m & 5 else None, b if m & 10 else None))
        a += bool(m & 5)
        b += bool(m & 10)
    return out


def I(z):
    out = []
    for j, (s, a, b) in enumerate(z):
        t, an, bn = z[(j+1) % len(z)]
        if s == 3:
            out.extend([(1, a, None), (2, None, b)])
        elif s == 12:
            out.extend([(8, None, b), (4, a, None)])
        elif (s, t) == (1, 2):
            out.append((3, a, bn))
        elif (s, t) == (8, 4):
            out.append((12, an, b))
        elif (z[j-1][0], s) not in [(1, 2), (8, 4)]:
            out.append((s, a, b))
    return out


def Q(z, sign):
    return [((s & 10) | (zn[0] & 5), zn[1], b)
            for i, (s, a, b) in enumerate(z) for zn in [z[(i+sign) % len(z)]]]


def L(z, sign):
    ret = []
    for s, a, b in z:
        t = (s >> 2) | ((s & 3) << 2)
        if a is not None and b is not None:
            t ^= s & (12 if sign == 1 else 3)
        ret.append((t, a, b))
    return ret


def step(z, sign):
    # A common pre-I event convention in both directions.
    if sign == 1:
        return z, L(Q(I(z), 1), 1)
    before_i = Q(L(z, -1), -1)
    return before_i, I(before_i)


def events(z):
    return {a: (b, m) for m, a, b in z if a is not None and b is not None}


def expected(d, t, sign):
    def pairs(delta, mask):
        return {a: ((a+delta) % d, mask) for a in range(d)}
    if sign == 1:
        j = (isqrt(8*t+9)-3)//4
        l = 2*j+1
        h = t-j*(2*j+3)
        size = d*(l + (h > 0) + (h > l))
        if h == 0:
            return size, pairs(-2*j, 3)
        if h == l:
            return size, pairs(-2*j-1, 12)
        if h == l+1:
            return size, pairs(-2*j-1, 15)
    else:
        if t == 0:
            return d, pairs(1, 15)
        if t == 1:
            return d, pairs(2, 12)
        j = (isqrt(4*t+1)-1)//2
        h = t-j*(j+1)
        size = d*(2*j + (h > 0) + (h > 1))
        if h < 2:
            return size, pairs(j+2, 3 if h == 0 else 12)
    return size, {}


def family(d, sign, csv):
    word = '3'*d
    z = parse(word)
    # Include an extra step to avoid right-censoring a contact run.
    stop = 25*d*d + 10*d + 10
    log = defaultdict(list)
    contacts = 0
    for t in range(stop+1):
        n = len(z)
        y, z = step(z, sign)
        pairs = events(y)
        assert (n, pairs) == expected(d, t, sign), (d, sign, t, n, pairs)
        contacts += len(pairs)
        for a, (b, m) in pairs.items():
            log[a, b].append(t)
            if d <= 3 and t <= 55 and a == 0:
                csv.writerow(['family', word, sign, d, t, n, a, b, format(m, 'X')])
    assert len(log) == d*d
    triples = 0
    for (a, b), times in log.items():
        selected = [t for t in times if t < stop and t+1 not in times and (sign > 0 or t > 0)]
        assert len(selected) >= 4
        for t in selected:
            if sign == 1:
                r = (isqrt(8*t+9)-3)//2
                assert t == r*(r+3)//2 and b == (a-r) % d
            else:
                j = (isqrt(4*(t-1)+1)-1)//2
                assert t == j*(j+1)+1 and b == (a+j+2) % d
        for x, y, z in zip(selected, selected[1:], selected[2:]):
            assert z-2*y+x == d*d*(1 if sign == 1 else 2)
            triples += 1
    return (stop+1, contacts, triples)


def witnesses(csv):
    # Common rotation of inverse words puts A0 then B0 at sites 0 and 1.
    for sign, block, d, target, masks in (
        (1, 'C'+'0'*11, 3, [0, 1, 43, 93], 'CF3C'),
        (1, 'C0', 7, [0, 1, 43, 133], 'CF3C'),
        (-1, '480000', 2, [0, 1, 18, 19, 44], '3C3C3'),
        (-1, '48', 3, [0, 1, 18, 19, 54], '3C3C3'),
    ):
        word = block*d
        z = parse(word)
        times, colors = [], ''
        for t in range(target[-1]+1):
            n = len(z)
            y, z = step(z, sign)
            b, m = events(y).get(0, (None, 0))
            if b == 0:
                times.append(t)
                colors += format(m, 'X')
                csv.writerow(['witness', word, sign, d, t, n, 0, 0, format(m, 'X')])
        assert times == target and colors == masks


def main():
    if not __debug__:
        raise RuntimeError('Checks require assertions enabled')
    csv = writer(sys.stdout, lineterminator='\n')
    csv.writerow(['case', 'initial', 'sign', 'copies', 'elapsed', 'length', 'A', 'B', 'pre_I_mask'])
    rows = [family(d, sign, csv) for d in range(1, 9) for sign in (1, -1)]
    witnesses(csv)
    print('d=1..8 both signs, steps, contacts, selected triples', tuple(map(sum, zip(*rows))),
          'and 4 witnesses OK', file=sys.stderr)


if __name__ == '__main__':
    main()

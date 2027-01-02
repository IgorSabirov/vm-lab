"""Attribute the second-step length change to the input site that emitted it.

The sum of charges equals L2-L1. The charge of one site is the quantity
whose mean is <Δ2>/n on every ring large enough to hold its window.
"""
from __future__ import annotations

from core import D, colour_nibble, step


DR = {}
for _z in (0, 1):
    _c = (2 + 8 * _z, 1 + 4 * _z, 9 + 4 * _z, 6 + 8 * _z)
    for _a, _b in zip(_c, _c[1:] + _c[:1]):
        DR[_a] = _b


def mir(x: int) -> int:
    return ((x & 5) << 1) | ((x & 10) >> 1)


DL = {mir(k): mir(v) for k, v in DR.items()}
INV_DL = {v: k for k, v in DL.items()}
INV_DR = {v: k for k, v in DR.items()}


def d_local(w, i: int, sign: int) -> int:
    """One lower nibble after D. Neighbours i-1 and i+1 must exist. Zeros stay zero."""
    if sign > 0:
        a = DR[w[i]] if ((w[i - 1] & 3) == 3 and w[i] in DR) else w[i]
        return DL[a] if ((w[i + 1] & 3) == 3 and a in DL) else a
    a = INV_DL[w[i]] if ((w[i + 1] & 3) == 3 and w[i] in INV_DL) else w[i]
    return INV_DR[a] if ((w[i - 1] & 3) == 3 and a in INV_DR) else a


def colour_of(nib: int, sign: int, law: str) -> int:
    return colour_nibble(nib & 15, law, sign) & 15


def _rewrite_parts(b, w):
    """Return (uppers, lowers, anchors) after rewrite, before transport.

    anchors[k] is the input index of the left parent of output node k.
    """
    n = len(b)
    p = [-1 if w[i] else (b[i] & 15) for i in range(n)]
    ub, ul, anchors = [], [], []
    for i in range(n):
        z = p[i]
        j = (i + 1) % n
        pair = (z, p[j])
        if z in (3, 12):
            if z == 3:
                ub.extend((b[i] & 5, b[i] & 10))
            else:
                ub.extend((b[i] & 10, b[i] & 5))
            ul.extend((0, 0))
            anchors.extend((i, i))
        elif pair in ((1, 2), (8, 4)):
            ub.append(b[i] | b[j])
            ul.append(0)
            anchors.append(i)
        elif (p[i - 1], z) not in ((1, 2), (8, 4)):
            ub.append(b[i] & 15)
            ul.append(w[i] & 15)
            anchors.append(i)
    return ub, ul, anchors


def _visible(ub, ul, sign, law):
    """Transport then colour. p[i] is the nibble rewrite sees, or -1 if occupied."""
    n = len(ub)
    if sign > 0:
        raw_b = [((ub[i] & 10) | (ub[(i + 1) % n] & 5)) for i in range(n)]
        raw_w = [((ul[i] & 10) | (ul[(i + 1) % n] & 5)) for i in range(n)]
        col = [colour_nibble(x, law, 1) & 15 for x in raw_b]
    else:
        # Minus colours before transport. ub here is already the pre-transport upper
        # of the SECOND step, so the caller passes the post-colour? See charges().
        raw_b = [((ub[i] & 5) | (ub[(i + 1) % n] & 10)) for i in range(n)]
        raw_w = [((ul[i] & 5) | (ul[(i + 1) % n] & 10)) for i in range(n)]
        col = [x & 15 for x in raw_b]
    return [-1 if raw_w[i] else col[i] for i in range(n)]


def charges(b, w, sign, law):
    """Per-input-site contribution to the second length change. Sums to Δ2."""
    b = [x & 15 for x in b]
    w = [x & 15 for x in w]
    n = len(b)
    if sign > 0:
        w1 = D(w, 1)
        ub, ul, anchors = _rewrite_parts(b, w1)
        seen = _visible(ub, ul, +1, law)
    else:
        coloured = [colour_nibble(x, law, -1) & 15 for x in b]
        # transport minus, then rewrite, then D
        tb = [((coloured[i] & 5) | (coloured[(i + 1) % n] & 10)) for i in range(n)]
        tw = [((w[i] & 5) | (w[(i + 1) % n] & 10)) for i in range(n)]
        ub0, ul0, anchors = _rewrite_parts(tb, tw)
        ul = D(ul0, -1)
        # second step: colour, then transport, then the rewrite decisions
        ub = [colour_nibble(x, law, -1) & 15 for x in ub0]
        seen = _visible(ub, ul, -1, law)
    out = [0] * n
    m = len(seen)
    for i in range(m):
        z = seen[i]
        j = (i + 1) % m
        if z in (3, 12):
            out[anchors[i]] += 1
        elif (z, seen[j]) in ((1, 2), (8, 4)):
            out[anchors[i]] -= 1
    return out


def delta2(b, w, sign, law):
    b1, w1 = step(b, w, sign, law)
    b2, w2 = step(b1, w1, sign, law)
    return len(b2) - len(b1)

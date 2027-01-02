"""Stream the second-step charge at the origin from the transition rules.

This is a local diagnostic. The negative stream requires the right
boundary through i+5, seven raw sites including i-1. For exact sums
use minus_ring.cc and second/transfer906.py.

Sites are fed left to right, starting at the left neighbour of the origin.
A symbol is scored when the two symbols to its right exist: the rewrite
branch at a symbol reads that symbol and the next, and a merge also reads
the branch of the next symbol.
"""
from __future__ import annotations

from charge import colour_of, d_local

MERGE = {(1, 2), (8, 4)}


def _p_plus(law, left, right):
    u, L = left
    ur, Lr = right
    raw_b = (u & 10) | (ur & 5)
    raw_w = (L & 10) | (Lr & 5)
    if raw_w:
        return -1
    return colour_of(raw_b, +1, law)


def _p_minus(left, right):
    """Uppers are already coloured. Transport, then the rewrite sees the mix."""
    u, L = left
    ur, Lr = right
    raw_b = (u & 5) | (ur & 10)
    raw_w = (L & 5) | (Lr & 10)
    if raw_w:
        return -1
    return raw_b & 15


def _branch(p, nxt):
    if p in (3, 12):
        return 1
    if (p, nxt) in MERGE:
        return -1
    return 0


class Stream:
    """Plus ray. D runs before rewrite, colour runs after transport."""

    def __init__(self, law, origin=0):
        self.law = law
        self.origin = origin
        self.open = None
        self.syms = []
        self.scored = 0
        self.charge = 0

    def _emit(self, anchor, u, L):
        self.syms.append((anchor, u & 15, L & 15))
        while len(self.syms) >= self.scored + 3:
            k = self.scored
            p = _p_plus(self.law, self.syms[k][1:], self.syms[k + 1][1:])
            pn = _p_plus(self.law, self.syms[k + 1][1:], self.syms[k + 2][1:])
            if self.syms[k][0] == self.origin:
                self.charge += _branch(p, pn)
            self.scored = k + 1

    def feed(self, b, w, idx):
        b &= 15
        w &= 15
        if self.open is None:
            self.open = (b, w, idx, False)
            return
        ob, ow, oi, ogate = self.open
        if ow == 0 and ob in (3, 12):
            if ob == 3:
                self._emit(oi, ob & 5, 0)
                self._emit(oi, ob & 10, 0)
            else:
                self._emit(oi, ob & 10, 0)
                self._emit(oi, ob & 5, 0)
        elif ow == 0 and w == 0 and (ob, b) in MERGE:
            self._emit(oi, ob | b, 0)
            self.open = None
            return
        else:
            left = 3 if ogate else 0
            right = 3 if (w & 3) == 3 else 0
            L = d_local([left, ow, right], 1, +1)
            self._emit(oi, ob, L)
        self.open = (b, w, idx, (ow & 3) == 3)

    def close(self):
        if self.open is not None:
            ob, ow, oi, ogate = self.open
            if ow == 0 and ob in (3, 12):
                if ob == 3:
                    self._emit(oi, ob & 5, 0)
                    self._emit(oi, ob & 10, 0)
                else:
                    self._emit(oi, ob & 10, 0)
                    self._emit(oi, ob & 5, 0)
            else:
                left = 3 if ogate else 0
                self._emit(oi, ob, d_local([left, ow, 0], 1, +1))
            self.open = None
        return self.charge


def charge_plus(sites, law):
    """sites[0] is the left neighbour of the origin. Returns the origin's charge."""
    st = Stream(law, origin=0)
    for k, (b, w) in enumerate(sites):
        st.feed(b, w, k - 1)
    return st.close()


def charge_minus(sites, law):
    """Minus: colour, transport, rewrite, then D, then colour, transport, rewrite."""
    n = len(sites)
    coloured = [colour_of(b, -1, law) for b, _ in sites]
    nodes = []
    for i in range(n - 1):
        b0, w0 = coloured[i], sites[i][1]
        b1, w1 = coloured[i + 1], sites[i + 1][1]
        nodes.append((i, (b0 & 5) | (b1 & 10), (w0 & 5) | (w1 & 10)))
    sym = []
    i = 0
    while i < len(nodes):
        idx, u, t = nodes[i]
        nxt = nodes[i + 1] if i + 1 < len(nodes) else None
        z = None if t else (u & 15)
        zn = None if nxt is None or nxt[2] else (nxt[1] & 15)
        if z in (3, 12):
            if z == 3:
                sym.append((idx, u & 5, 0))
                sym.append((idx, u & 10, 0))
            else:
                sym.append((idx, u & 10, 0))
                sym.append((idx, u & 5, 0))
            i += 1
        elif nxt is not None and (z, zn) in MERGE:
            sym.append((idx, (u | nxt[1]) & 15, 0))
            i += 2
        else:
            sym.append((idx, u & 15, t & 15))
            i += 1
    lows = [s[2] for s in sym]
    shifted = []
    for i in range(len(sym)):
        if 0 < i < len(lows) - 1:
            shifted.append(d_local(lows, i, -1))
        else:
            shifted.append(lows[i])
    scored = [(s[0], colour_of(s[1], -1, law), shifted[i]) for i, s in enumerate(sym)]
    ps = []
    for i in range(len(scored) - 1):
        ps.append(_p_minus(scored[i][1:], scored[i + 1][1:]))
    total = 0
    for i in range(len(scored)):
        if scored[i][0] != 1:
            continue
        nxt = ps[i + 1] if i + 1 < len(ps) else None
        total += _branch(ps[i] if i < len(ps) else None, nxt)
    return total

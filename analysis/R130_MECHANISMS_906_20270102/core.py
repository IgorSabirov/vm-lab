"""Mechanisms past the 906.2 certificates.

The geometric lock is a theorem: no colour law opens a closed cycle.
What remains is an operator on the preparation. Open deposition is lossy
on the crystal alone; the tape below is part of the state, written by the
forward map, and is not an external schedule. The second-step tally counts both signs of one law. Under S the two
signs match. Under G the reverse ray grows more on the second step, and
that ensemble gap is not the sign of a deadline on one orbit: along
221/328 the deadline sign passes through zero and flips.
"""
from __future__ import annotations

AA = 5 | 16 | 64
BB = 10 | 32

_dr = {}
for z in (0, 1):
    c = (2 + 8 * z, 1 + 4 * z, 9 + 4 * z, 6 + 8 * z)
    _dr.update(zip(c, c[1:] + c[:1]))


def _mir(x: int) -> int:
    return ((x & 5) << 1) | ((x & 10) >> 1)


_dl = {_mir(k): _mir(v) for k, v in _dr.items()}
_inv = lambda d: {v: k for k, v in d.items()}
_tables = {1: ((_dr, -1), (_dl, 1)), -1: ((_inv(_dl), 1), (_inv(_dr), -1))}


def D(w, s: int):
    w = list(w)
    n = len(w)
    for table, offset in _tables[s]:
        w = [table.get(x, x) if (w[(i + offset) % n] & 3) == 3 else x for i, x in enumerate(w)]
    return w


def S(m: int) -> int:
    return ((m & 3) << 2) | ((m & 15) >> 2)


def C(m: int, d: int) -> int:
    return S(m) ^ ((m & 12) if d > 0 else (m & 3))


def colour_nibble(m: int, law: str, sign: int) -> int:
    c = m & 15
    if law == "S" or not (c & 5 and c & 10):
        nibble = S(c)
    elif law == "G":
        nibble = C(c, sign)
    else:
        raise ValueError(law)
    return (m & 112) | nibble


def transport(b, w, s: int):
    a, c = (BB, AA) if s > 0 else (AA, BB)
    n = len(b)
    nb, nw = [], []
    for i in range(n):
        j = (i + 1) % n
        nb.append((b[i] & a) | (b[j] & c))
        nw.append((w[i] & a) | (w[j] & c))
    return nb, nw


def rewrite(b, w, s: int):
    n = len(b)
    p = [-1 if w[i] else (b[i] & 15) for i in range(n)]
    nb, nw = [], []
    for i in range(n):
        z = p[i]
        j = (i + 1) % n
        pair = (z, p[j])
        if z in (3, 12):
            if z == 3:
                nb.extend((b[i] & AA, b[i] & BB))
            else:
                nb.extend((b[i] & BB, b[i] & AA))
            nw.extend((0, 0))
        elif pair in ((1, 2), (8, 4)):
            nb.append(b[i] | b[j])
            nw.append(0)
        elif (p[i - 1], z) not in ((1, 2), (8, 4)):
            nb.append(b[i])
            nw.append(w[i])
    return nb, nw


def step(b, w, sign: int, law: str):
    """One classical step. Plus rewrites, then colours. Minus colours, then rewrites."""
    b, w = list(b), list(w)
    if sign > 0:
        w = D(w, 1)
        b, w = rewrite(b, w, 1)
        b, w = transport(b, w, 1)
        b = [colour_nibble(x, law, 1) for x in b]
    else:
        b = [colour_nibble(x, law, -1) for x in b]
        b, w = transport(b, w, -1)
        b, w = rewrite(b, w, -1)
        w = D(w, -1)
    return b, w


def first_length_change(upper, lower, sign: int, law: str, limit: int = 200):
    """First tick at which classical length changes. None means none inside the limit.

    Geometric admission is a different number: a door can be open for many
    ticks before the colour law takes it. G on 221/328 is the example.
    """
    b, w = list(upper), list(lower)
    n0 = len(b)
    for t in range(1, limit + 1):
        b, w = step(b, w, sign, law)
        if len(b) != n0:
            return {"tick": t, "delta": len(b) - n0, "upper": hx(b), "lower": hx(w)}
    return {"tick": None, "delta": 0, "upper": hx(b), "lower": hx(w)}


def parse(text: str):
    t = text.strip()
    if not t or any(c not in "0123456789abcdefABCDEF" for c in t):
        raise ValueError("шестнадцатеричное слово")
    return [int(c, 16) for c in t]


def hx(word) -> str:
    return "".join(format(v & 15, "X") for v in word)


def carriers(upper):
    A = {i for i, x in enumerate(upper) if x & 5}
    B = {i for i, x in enumerate(upper) if x & 10}
    return A, B


def orbit(upper, lower, limit: int = 50000):
    """Finite orbit of F in the frame where the A-pattern is at rest.

    Matches Lock/general.py: a door is a vacuum split or a vacuum merge pair.
    Locked means neither door occurs on the cycle, for any sign sequence.
    """
    if len(upper) != len(lower) or not upper:
        raise ValueError("равная ненулевая длина")
    n = len(upper)
    A, B0 = carriers(upper)
    w = list(lower)
    B = set(B0)
    initial = (tuple(w), frozenset(B))
    first = None
    last = None
    doors_at = None
    for t in range(limit):
        d = D(w, 1)
        vacant = {i for i, m in enumerate(d) if m == 0}
        doors = [("split", i, i) for i in sorted(vacant & A & B)]
        for i in sorted((vacant & A) - B):
            for r in (1, -1):
                j = (i + r) % n
                if j in B and j not in A and j in vacant:
                    doors.append(("forward_pair" if r == 1 else "backward_pair", i, j))
        if doors:
            if first is None:
                first = t
                doors_at = doors[0]
            last = t
        w = [(d[i] & 5) | (d[i - 1] & 10) for i in range(n)]
        B = {(i + 1) % n for i in B}
        if (tuple(w), frozenset(B)) == initial:
            return {
                "period": t + 1,
                "first_plus": None if first is None else first + 1,
                "first_minus": None if last is None else t + 1 - last,
                "locked": first is None,
                "door": doors_at,
                "A": sorted(A),
                "B": sorted(B0),
            }
    return {
        "period": None,
        "first_plus": None if first is None else first + 1,
        "first_minus": None,
        "locked": None,
        "door": doors_at,
        "A": sorted(A),
        "B": sorted(B0),
    }


def witness(upper, lower, info=None):
    """Colouring that realises the first positive door, classical S, no probe.

    Unselected carriers are double colours 5 and 10, so they never draw a pure picture.
    The two chosen sites get one-bit colours whose phase matches the number of S steps.
    """
    info = info or orbit(upper, lower)
    if info["locked"] or info["period"] is None or info["door"] is None:
        return None
    n = len(upper)
    t = info["first_plus"] - 1
    kind, a, b = info["door"]
    A, B = carriers(upper)
    initial_B = (b - t) % n
    start_low = (kind != "backward_pair") == (t % 2 == 0)
    chosen = [(5 if i in A else 0) | (10 if i in B else 0) for i in range(n)]
    chosen[a] = (chosen[a] & 10) | (1 if start_low else 4)
    chosen[initial_B] = (chosen[initial_B] & 5) | (2 if start_low else 8)
    return {"upper": hx(chosen), "kind": kind, "tick": info["first_plus"], "sites": (a, initial_B)}


def realise(upper_hex: str, lower_hex: str, tick: int, kind: str):
    """Run classical S forward and report the first length change. Uses this package's step."""
    b = parse(upper_hex)
    w = parse(lower_hex)
    n0 = len(b)
    for t in range(1, tick + 1):
        b, w = step(b, w, 1, "S")
        if len(b) != n0:
            delta = len(b) - n0
            expect = 1 if kind == "split" else -1
            return {"tick": t, "delta": delta, "ok": t == tick and delta == expect}
    return {"tick": None, "delta": 0, "ok": False}


def _flip(word, index: int, bit: int):
    out = list(word)
    out[index] ^= bit
    return out


def lifts(upper, lower, radius: int = 1, limit: int = 50000):
    """Minimum preparation changes that open a locked cycle, or close an open one.

    Lower flips change the substrate the theorem actually quantifies.
    Upper flips change which sites carry A or B. A locked cycle stays locked
    under every colour law, so one of these two supports has to move.
    """
    base = orbit(upper, lower, limit)
    n = len(lower)
    rows = []
    for i in range(n):
        for bit in (1, 2, 4, 8):
            trial = _flip(lower, i, bit)
            info = orbit(upper, trial, limit)
            if info["locked"] is None or info["locked"] == base["locked"]:
                continue
            w = witness(upper, trial, info) if not info["locked"] else None
            rows.append({
                "where": "lower",
                "index": i,
                "bit": bit,
                "word": hx(trial),
                "distance": 1,
                "locked": info["locked"],
                "first_plus": info["first_plus"],
                "first_minus": info["first_minus"],
                "period": info["period"],
                "witness": None if w is None else w["upper"],
                "operation": None if w is None else w["kind"],
            })
    if radius >= 1:
        for i in range(n):
            for bit in (1, 2, 4, 8):
                trial = _flip(upper, i, bit)
                if (trial[i] & 5) == (upper[i] & 5) and (trial[i] & 10) == (upper[i] & 10):
                    # Colour bit inside an already-present carrier class does not move A or B.
                    # Still a legal preparation change; keep it. The test above is informational.
                    pass
                info = orbit(trial, lower, limit)
                if info["locked"] is None or info["locked"] == base["locked"]:
                    continue
                w = witness(trial, lower, info) if not info["locked"] else None
                rows.append({
                    "where": "upper",
                    "index": i,
                    "bit": bit,
                    "word": hx(trial),
                    "distance": 1,
                    "locked": info["locked"],
                    "first_plus": info["first_plus"],
                    "first_minus": info["first_minus"],
                    "period": info["period"],
                    "witness": None if w is None else w["upper"],
                    "operation": None if w is None else w["kind"],
                })
    return {"base": {k: base[k] for k in ("period", "locked", "first_plus", "first_minus", "A", "B")}, "moves": rows}


def earliest(upper, lower, limit: int = 50000):
    """Among one-bit lower edits, the preparations that pull the first negative door forward.

    The theorem forbids every negative rearrangement of the original word before first_minus.
    Shortening that wait is a change of the lower word, not of the colour law.
    """
    base = orbit(upper, lower, limit)
    if base["locked"] or base["first_minus"] is None:
        return {"base": base["first_minus"], "best": []}
    found = []
    n = len(lower)
    for i in range(n):
        for bit in (1, 2, 4, 8):
            trial = _flip(lower, i, bit)
            info = orbit(upper, trial, limit)
            if info["locked"] or info["first_minus"] is None:
                continue
            if info["first_minus"] < base["first_minus"]:
                found.append({
                    "word": hx(trial),
                    "index": i,
                    "bit": bit,
                    "first_plus": info["first_plus"],
                    "first_minus": info["first_minus"],
                    "saved": base["first_minus"] - info["first_minus"],
                })
    found.sort(key=lambda r: (r["first_minus"], r["index"], r["bit"]))
    return {"base_plus": base["first_plus"], "base_minus": base["first_minus"], "best": found}


def second_step(n: int = 3):
    """Exact step-1 and step-2 length sums on the uniform ensemble of nibbles.

    Both signs of S and both signs of G. No tags and no probe. The comparison
    that mixes minus-G with plus-S is returned separately and is not the
    same-law gap.
    """
    if n < 2 or n > 3:
        raise ValueError("exact tally is implemented for n=2 and n=3")
    codes = 16 ** (2 * n)

    def accum(sign, law):
        joint = {}
        for code in range(codes):
            u, w = [], []
            x = code
            for _ in range(n):
                u.append(x & 15)
                x >>= 4
            for _ in range(n):
                w.append(x & 15)
                x >>= 4
            b1, w1 = step(u, w, sign, law)
            d1 = len(b1) - n
            b2, w2 = step(b1, w1, sign, law)
            d2 = len(b2) - len(b1)
            key = (d1, d2)
            joint[key] = joint.get(key, 0) + 1
        return joint

    def moments(joint):
        total = sum(joint.values())
        s1 = s2 = s11 = both = pos = neg = still = 0
        npos = nneg = nstill = 0
        for (d1, d2), c in joint.items():
            s1 += d1 * c
            s2 += d2 * c
            s11 += d1 * d2 * c
            both += c if (d1 > 0 and d2 > 0) else 0
            if d1 > 0:
                pos += d2 * c
                npos += c
            elif d1 < 0:
                neg += d2 * c
                nneg += c
            else:
                still += d2 * c
                nstill += c
        return {
            "inputs": total,
            "sum1": s1,
            "sum2": s2,
            "sum2_after_growth": pos,
            "sum2_after_shrink": neg,
            "sum2_after_still": still,
            "mean1": s1 / total,
            "mean2": s2 / total,
            "mean1_over_n": (s1 / total) / n,
            "mean2_over_n": (s2 / total) / n,
            "cross": s11 / total,
            "mean2_after_growth": None if not npos else pos / npos,
            "mean2_after_shrink": None if not nneg else neg / nneg,
            "mean2_after_still": None if not nstill else still / nstill,
            "p_two_growths": both / total,
        }

    plus = moments(accum(1, "S"))
    minus_s = moments(accum(-1, "S"))
    plus_g = moments(accum(1, "G"))
    minus = moments(accum(-1, "G"))
    target = 255 / 32768
    step1 = all(
        row["sum1"] * 32768 == row["inputs"] * n * 255
        for row in (plus, minus_s, plus_g, minus)
    )
    return {
        "n": n,
        "mu": target,
        "plus_S": plus,
        "minus_S": minus_s,
        "plus_G": plus_g,
        "minus_G": minus,
        "step1_matches_mu": step1,
        "gap_same_G": minus["sum2"] - plus_g["sum2"],
        "gap_mixed_minusG_plusS": minus["sum2"] - plus["sum2"],
        "gap_same_G_by_class": {
            "growth": minus["sum2_after_growth"] - plus_g["sum2_after_growth"],
            "still": minus["sum2_after_still"] - plus_g["sum2_after_still"],
            "shrink": minus["sum2_after_shrink"] - plus_g["sum2_after_shrink"],
        },
    }


class Tape:
    """Reversible embedding of an open threshold gate.

    The crystal map alone is not injective: every draw below the threshold
    adds the same node. The tape stores the draw and the accepted bit.
    Inverse checks the crystal and only then pops the record. A mismatch
    refuses without shortening the tape. It does not resample and it does
    not read an outside journal. Drop the tape and the inverse refuses.
    This gate does not reverse druse growth.
    """

    def __init__(self):
        self.nodes = []
        self.tape = []

    def clone(self):
        other = Tape()
        other.nodes = list(self.nodes)
        other.tape = [tuple(r) for r in self.tape]
        return other

    def forward(self, draw: int, threshold: int, target: int):
        if not isinstance(draw, int) or not isinstance(threshold, int):
            raise ValueError("integer gate only; a float comparison is not this certificate")
        accept = draw < threshold
        self.tape.append((draw, threshold, target, accept, len(self.nodes)))
        if accept:
            self.nodes.append(target)
        return accept

    def inverse(self):
        if not self.tape:
            raise RuntimeError("no tape: the open map is not reversed")
        draw, threshold, target, accept, size = self.tape[-1]
        if accept:
            if not self.nodes or self.nodes[-1] != target or len(self.nodes) != size + 1:
                raise RuntimeError("tape does not match the crystal; refusing a guessed undo")
            self.nodes.pop()
        elif len(self.nodes) != size:
            raise RuntimeError("tape does not match the crystal")
        self.tape.pop()
        return draw, threshold, target, accept


def margin_roundtrip(draws):
    """Each item is (draw, threshold, target). Returns whether state and draws return."""
    gate = Tape()
    for draw, threshold, target in draws:
        gate.forward(draw, threshold, target)
    back = []
    while gate.tape:
        back.append(gate.inverse())
    back.reverse()
    return gate.nodes == [] and back == [(d, t, g, d < t) for d, t, g in draws]


def not_injective_without_tape():
    """Two draws under the same threshold produce one crystal and cannot be separated."""
    a, b = Tape(), Tape()
    a.forward(1, 5, 7)
    b.forward(2, 5, 7)
    return a.nodes == b.nodes and a.tape != b.tape

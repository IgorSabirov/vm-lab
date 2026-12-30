"""Dense controls. Adapted from PairClock_906/covers.py."""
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


law="G"
def L(z, sign):
    ret = []
    for s, a, b in z:
        t = s
        hit=a is not None and b is not None
        if (hit and law in 'SYGV') or (not hit and law in 'SXG'):
            t = (s >> 2) | ((s & 3) << 2)
            if hit and law in 'VG':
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



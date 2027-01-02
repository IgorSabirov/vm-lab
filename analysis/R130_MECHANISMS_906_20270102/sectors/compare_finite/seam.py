"""Independent cyclic word count for the second increment of untagged 906.2.

A cell is a pair (A,B). Each port value stores upper colour in the low two
bits and the lower state above them. In 906.2 each port has 16 values.
No repository imports. Requires only the Python 3 standard library.
"""
from collections import Counter, defaultdict
from itertools import product


def symbol(d):
    return (d & 1) + ((d & 4) >> 1), ((d & 2) >> 1) + ((d & 8) >> 2)


MERGE = {(symbol(1), symbol(2)): symbol(3), (symbol(8), symbol(4)): symbol(12)}
SPLIT = {v: k for k, v in MERGE.items()}
EVENTS = tuple((s,) for s in SPLIT) + tuple(MERGE)
FOCUS = {s for ev in EVENTS for s in ev}
NAMES = ('3', 'C', '12', '84')


def color(x, law, sign):
    joint = law == 'G' and (x[0] % 4) and (x[1] % 4)
    table = ((0, 2, 3, 1) if sign > 0 else (0, 3, 1, 2)) if joint else (0, 2, 1, 3)
    return tuple((v & ~3) | table[v % 4] for v in x)


def step_edge(a, b, law, sign):
    if sign > 0:
        return color((b[0], a[1]), law, 1)
    return color(a, law, -1)[0], color(b, law, -1)[1]


def inverse_words(w):
    # Undo the first rewrite on the interior of a matched output word.
    raw = []
    i = 0
    while i < len(w):
        p = w[i:i + 2]
        if p in MERGE:
            raw.append(MERGE[p])
            i += 2
        else:
            raw.extend(SPLIT.get(w[i], (w[i],)))
            i += 1
    # A boundary letter can be a plain letter, minus a forbidden incoming
    # merge, or the end of a split that began just outside the word.
    left = [((raw[0],), 1)]
    right = [((raw[-1],), 1)]
    for p, d in MERGE.items():
        if w[0] == p[1]:
            left.extend([(p, -1), ((d,), 1)])
        if w[-1] == p[0]:
            right.extend([(p, -1), ((d,), 1)])
    if len(raw) == 1:
        assert len(left) == len(right) == 1
        yield tuple(raw), 1
        return
    for (u, a), (v, b) in product(left, right):
        yield u + tuple(raw[1:-1]) + v, a*b


def expansions(cells, law, sign):
    # Enumerate edges forwards, without solving for the inverse colour.
    edges = defaultdict(lambda: defaultdict(list))
    for a, b in product(cells, repeat=2):
        c = step_edge(a, b, law, sign)
        if c in FOCUS:
            edges[c][a].append(b)
    ans = []
    for event in EVENTS:
        windows = [(a,) for a in cells]
        for c in event:
            windows = [w + (b,) for w in windows for b in edges[c][w[-1]]]
        assert len(windows) == len(cells)
        coefs = Counter()
        for w in windows:
            for u, weight in inverse_words(w):
                coefs[u] += weight
        ans.append({w: z for w, z in coefs.items() if z})
    return ans


def periodic(w, n):
    return w[n:] == w[:-n]


def scaled(coefs, q, n):
    return sum(c * q**(6 - min(len(w), n)) for w, c in coefs.items()
               if len(w) <= n or periodic(w, n))


def signature(coefs):
    out = []
    for k in sorted(set(map(len, coefs))):
        assert k <= 6
        words = [(w, c) for w, c in coefs.items() if len(w) == k]
        out.append((k, sum(c for w, c in words),
                    [sum(c for w, c in words if periodic(w, n)) for n in range(2, k)]))
    return out


def direct_two(cells, law, sign):
    # Sum on both sites before dividing by 2. No inverse words in this test.
    hits = Counter()
    for a, b in product(cells, repeat=2):
        if (a, b) in MERGE:
            u = (MERGE[a, b],)
        elif (b, a) in MERGE:
            u = (MERGE[b, a],)
        else:
            u = SPLIT.get(a, (a,)) + SPLIT.get(b, (b,))
        v = tuple(step_edge(x, y, law, sign) for x, y in zip(u, u[1:] + u[:1]))
        for x, y in zip(v, v[1:] + v[:1]):
            if x in SPLIT:
                hits[(x,)] += 1
            if (x, y) in MERGE:
                hits[(x, y)] += 1
    return tuple(hits[b] for b in EVENTS)


def formulas(h, law, sign):
    q = h*h
    p = ((h+1)*q - 1)**2
    gplus = [p, p - 2*q**3, q**2 - 2*(h+1)*q + 1, 1, 0]
    if law == 'S':
        limit = 2*q**5 + ((h-1)**2 - 2)*q**4 + 2*(h-1)*q**3 + q**2 - p
        gplus[0] += q**4 - 2*(h-1)*q**3 - q**2
        gplus[1] -= q**2
        return limit, gplus
    if sign > 0:
        return 2*q**5 - q**4 - p, gplus
    return 2*q**5 + (q-2)*q**4 - q*p, [
        q*p - 2*q**4, q**3 - 2*(h+1)*q**2 + q, q, 0, 0]


def check(h):
    cells = list(product(range(h), repeat=2))
    q = len(cells)
    for law, sign in product('SG', (1, -1)):
        words = expansions(cells, law, sign)
        scores = [tuple(scaled(d, q, n) for d in words) for n in range(2, 7)]
        assert tuple(2*x for x in scores[0]) == tuple(x*q**4 for x in direct_two(cells, law, sign))
        net = [a + b - c - d for a, b, c, d in scores]
        corr = [x - net[-1] for x in net]
        assert (net[-1], corr) == formulas(h, law, sign)
        if h == 16:
            print(law + ('+' if sign > 0 else '-'))
            for name, d in zip(NAMES, words):
                print(name, signature(d))
            print('limit branches', *scores[-1], 'net', net[-1])
            print('corrections n=2..6', *corr)
            print('sums per anchor n=2..6', *(x // q**(6-n) for n, x in enumerate(net, 2)))
    print('port size', h, 'OK')


if __name__ == '__main__':
    # h=16 is the original model. Other port sizes only test the counting formula.
    for h in (4, 8, 12, 16):
        check(h)

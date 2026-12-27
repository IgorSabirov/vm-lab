"""Independent finite checks of two-map reconstruction in Edge906, Python 3."""
from itertools import product
from pathlib import Path

CYCLE = (2, 1, 9, 6)


def collision(row, sign):
    z = tuple(int((w & 3) == 3) for w in row)
    return tuple(CYCLE[(CYCLE.index(w) + sign * (z[i-1] - z[(i+1) % len(row)])) % 4]
                 if w in CYCLE else w for i, w in enumerate(row))


def transport(row, sign):
    return tuple((w & 10) | (row[(i+sign) % len(row)] & 5) for i, w in enumerate(row))


def step(row, sign):
    if sign == 1:
        return transport(collision(row, 1), 1)
    return collision(transport(row, -1), -1)


def profiles(n):
    for x in product((0, 1), repeat=n):
        if all(not b or not (x[i-1] or x[(i-2) % n]) for i, b in enumerate(x)):
            yield x


def encode(a, b):
    n = len(a)
    return tuple(1-u + 2*(1-v) + 4*u*(v+b[(i+1) % n]) + 8*v*(u+a[i-1])
                 for i, (u, v) in enumerate(zip(a, b)))


def read(row):
    return tuple(int((x & 3) == 3) for x in row)


def check(n):
    pairs = 0
    for a, b in product(profiles(n), repeat=2):
        row = encode(a, b)
        for s in (1, -1):
            first = step(row, s)
            second = step(first, s)
            z1, z2 = read(first), read(second)
            aa = tuple(1-max(z1[(j-s) % n], z2[(j-2*s) % n]) for j in range(n))
            bb = tuple(1-max(x, y) for x, y in zip(z1, z2))
            if (aa, bb) != (a, b) or step(first, -s) != row:
                raise ValueError((n, a, b, s))
            for k, actual in enumerate((first, second), start=1):
                shifted = tuple(a[(j+s*k) % n] for j in range(n))
                if encode(shifted, b) != actual:
                    raise ValueError((n, a, b, s, k))
        pairs += 1
    return pairs


def test_half():
    initial = tuple(tuple(map(int, word)) for word in ('12220800', '12220080'))
    for sign in (1, -1):
        rows = initial
        for t in range(16):
            q = [tuple((w & 1) + ((w >> 1) & 1) for w in row) for row in rows]
            if rows[0] == rows[1] or q[0] != q[1] or sum(q[0]) != 4:
                raise ValueError((t, sign, rows))
            rows = tuple(step(row, sign) for row in rows)
            if any((x == y) != (t == 15) for x, y in zip(rows, initial)):
                raise ValueError(('period', t, sign))


if __name__ == '__main__':
    counts = [check(n) for n in range(1, 14)]
    if sum(counts) != 38751:
        raise ValueError(counts)
    test_half()
    table = 'N,pairs\n' + ''.join(f'{i},{x}\n' for i,x in enumerate(counts, 1))
    if Path(__file__).with_name('pairs.csv').read_text(encoding='ascii') != table:
        raise ValueError(table)
    print("OK: 38 751 pairs, N=1..13, both time directions, period-16 counterexample")

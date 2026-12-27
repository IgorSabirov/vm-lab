"""Independent two-layer full lattice sweep. Run python3 vtorus.py OUTPUT."""
import sys, csv, itertools
from pathlib import Path
from collections import Counter
assert __debug__

def logic(src, L, mode):
    # All x bits of one row are processed together. low, high are the low two bits of the four-neighbour sum.
    # Counts 0 and 4 agree on those two bits, which is sufficient since both are excluded.
    mask = (1 << L) - 1

    def w(a):
        return a << 1 & mask | a >> L - 1

    def e(a):
        return a >> 1 | (a & 1) << L - 1
    for b, y, h in zip(src[-1:] + src[:-1], src, src[1:] + src[:1]):
        r = w(y)
        s = e(y)
        m = b | h
        block = w(m) | e(m)
        low = b ^ h ^ r ^ s
        high = b & h ^ r & s ^ (b ^ h) & (r ^ s)
        g = low ^ high if mode == 2 else low & ~high
        yield (g & ~block)

def step(state, d, L, mode):
    p, x = state if d == 1 else state[::-1]
    y = tuple((i ^ j for i, j in zip(p, logic(x, L, mode))))
    return (x, y) if d == 1 else (y, x)

def initial(L, d):
    handles = [(-6, 0, 1, 0), (d, -7 + d, 0, 1)]
    a = [[0] * L for _ in range(2)]
    for k in range(2):
        for x, y, u, v in handles:
            for j in [k, k + 1]:
                a[k][(y + v * j) % L] |= 1 << (x + u * j) % L
    return tuple(map(tuple, a))
D4 = [(a, b, flip) for a, b in itertools.product((-1, 1), repeat=2) for flip in (0, 1)]

def coloured(state):
    out = {}
    for y, (p, x) in enumerate(zip(*state)):
        live = p | x
        while live:
            z = live & -live
            out[z.bit_length() - 1, y] = int(bool(z & p)) + 2 * bool(z & x)
            live ^= z
    return frozenset(((*r, c) for r, c in out.items()))

def toboard(pts, L):
    board = [[0] * L for _ in (0, 1)]
    for x, y, c in pts:
        for k in (0, 1):
            board[k][y] |= (c >> k & 1) << x
    return tuple(map(tuple, board))

def mov(points, L, dx, dy, op=(1, 1, 0)):
    a, b, f = op
    return frozenset(((((y if f else x) * a + dx) % L, ((x if f else y) * b + dy) % L, c) for x, y, c in points))

def norm(points, L):
    # Canonical under D4 and translations, without fixed reference cell.
    if not points:
        return ()
    return min((tuple(sorted(mov(w, L, -x, -y))) for g in D4 for w in (mov(points, L, 0, 0, g),) for x, y, _ in w))

def learn(L, mode, s):
    # Generate a dictionary from connected components. The smallest colour is just an anchor for exact cover.
    comp = set()
    for d in (-1, 0):
        pts = set(coloured(initial(L, d)))
        while pts:
            r = pts.pop()
            cc = {r}
            while True:
                add = {v for v in pts if any((((v[0] - x) % L, (v[1] - y) % L) in ((1, 0), (L - 1, 0), (0, 1), (0, L - 1)) for x, y, c in cc))}
                if not add:
                    break
                cc.update(add)
                pts.difference_update(add)
            for g in D4:
                comp.add(mov(cc, L, 0, 0, g))
    templates = set()
    mark = min((c for _, _, c in next(iter(comp))))
    for cc in comp:
        [(x, y)] = [(a, b) for a, b, c in cc if c == mark]
        base = mov(cc, L, -x, -y)
        following = coloured(step(toboard(base, L), s, L, mode))
        shifts = [(a, b) for a, b, c in following if c == mark and mov(base, L, a, b) == following]
        if len(shifts) == 1 and shifts[0] != (0, 0):
            templates.add((base, *shifts[0]))
    assert templates
    return (mark, sorted(templates, key=lambda t: tuple(sorted(t[0]))))

def parse(pts, nxt, L, lib):
    # Exact disjoint covers, with one further test of ballistic motion.
    mark, T = lib
    pins = [(x, y) for x, y, c in pts if c == mark]
    if len(pts) != len(pins) * len(T[0][0]):
        return None
    choices = []
    for x, y in pins:
        poss = []
        for shape, dx, dy in T:
            candidate = mov(shape, L, x, y)
            if candidate <= pts:
                poss.append((candidate, dx, dy))
        if not poss:
            return None
        choices.append(poss)
    valid = []
    for parts in itertools.product(*choices):
        if frozenset().union(*(p for p, _, _ in parts)) != pts:
            continue
        if frozenset().union(*(mov(p, L, u, v) for p, u, v in parts)) != nxt:
            continue
        valid.append(frozenset((p for p, _, _ in parts)))
    if len(valid) > 1:
        raise ValueError('Ambiguous decomposition')
    if valid:
        return valid[0]
    return None

def h_possible(pts, L):
    # Necessary condition for the protected two-line embedding, up to all translations and D4.
    for axis in (0, 1):
        coords = sorted({p[axis] for p in pts})
        if len(coords) < 2 or (len(coords) == 2 and coords[1] - coords[0] in (3, L - 3)):
            return True
    return False

def sequence(L, d, mode, s, lib):
    state = initial(L, d)
    trace = []
    pts = coloured(state)
    for j in range(2 * L + 1):
        z = step(state, s, L, mode)
        assert step(z, -s, L, mode) == state
        nxt = coloured(z)
        parts = parse(pts, nxt, L, lib)
        trace.append((pts, parts, h_possible(pts, L)))
        state, pts = (z, nxt)
    return trace

def scan(L, mode, s):
    lib = learn(L, mode, s)
    seq = [sequence(L, d, mode, s, lib) for d in (-1, 0)]
    both = list(zip(*seq))
    times = [(j, tuple((len(parts) for pts, parts, ok in pair))) for j, pair in enumerate(both) if all((parts is not None for pts, parts, ok in pair))]
    n = times[0][1]
    div = next((j for j, k in times if k[0] != k[1]), None)
    mid = next((j for j, k in times if k != n and k[0] == k[1]), None)
    return (lib, both, times, mid, div)

def bestalign(P, Q, L):
    # Each trial capable of matching at least one component is included.
    best = 0
    alignments = set()
    for g in D4:
        tr = [mov(q, L, 0, 0, g) for q in Q]
        shifts = set()
        for p, q in itertools.product(P, tr):
            a, b, c = min(p)
            shifts.update((((a - x) % L, (b - y) % L) for x, y, h in q if c == h))
        for dx, dy in shifts:
            mapped = frozenset((mov(q, L, dx, dy) for q in tr))
            k = len(mapped & P)
            if k > best:
                best = k
                alignments.clear()
            if k == best:
                alignments.add((g, dx, dy, mapped))
    return (best, alignments)

def features(pts, L):
    return Counter(((*sorted((min(abs(x - u), L - abs(x - u)), min(abs(y - v), L - abs(y - v)))), *sorted((c, k))) for (x, y, c), (u, v, k) in itertools.combinations(pts, 2)))

def propagate(pts, L, mode, s, length, lib):
    z = toboard(pts, L)
    for _ in range(length):
        z = step(z, s, L, mode)
    result = coloured(z)
    return (result, parse(result, coloured(step(z, s, L, mode)), L, lib))

def write(path, rows):
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def swapped(pts):
    return frozenset(((x, y, 3 - c if c < 3 else c) for x, y, c in pts))

def reverse_search(L, mode, back, fwd):
    # Search time lag, dihedral transform and translation without a prescribed match.
    for index, d in enumerate((-1, 0)):
        z = swapped(fwd[0][index][0])
        x, y, c = min(z)
        for h, pair in enumerate(back):
            target = pair[index][0]
            if len(z) != len(target):
                continue
            opt = []
            for g in D4:
                (u, v, _), = mov([(x, y, c)], L, 0, 0, g)
                for a, b, k in target:
                    if k == c and mov(z, L, a - u, b - v, g) == target:
                        opt.append((g, (a - u) % L, (b - v) % L))
            if opt:
                break
        assert len(opt) == 1
        (g, dx, dy), = opt
        for j in range(len(back) - h):
            assert mov(swapped(fwd[j][index][0]), L, dx, dy, g) == back[j + h][index][0]
        assert (h, g, dx, dy) == (L - 11, (-1, -1, 1), d % L, d % L)
        yield dict(L=L, mode=mode, d=d, lag=h, transform=g, dx=dx, dy=dy, checked=len(back) - h)

def run(out):
    out.mkdir(parents=True, exist_ok=True)
    scans = []
    controls = []
    aligns = []
    samples = []
    reverse = []
    for L in range(16, 129, 2):
        for mode, s in itertools.product((1, 2), (-1, 1)):
            lib, both, times, mid, div = scan(L, mode, s)
            if s < 0:
                back = both
            else:
                reverse.extend(reverse_search(L, mode, back, both))
            pending = sum((int(ok) for pair in both for _, _, ok in pair))
            assert not pending
            rec = dict(L=L,
                mode=mode,
                sign=s,
                frames=2 * len(both),
                H_geometry=pending,
                free_both=len(times),
                new_time=None,
                separation_time=None,
                end_of_first_flight=None,
                initial_matches=None,
                best_matches=None,
                alignments=None,
                unmatched_left=None,
                unmatched_right=None,
                phase_minus_out=None,
                phase_zero_out=None,
                free_counts=','.join(map(str, sorted({len(parts) for pair in both for _, parts, _ in pair if parts is not None}))))
            scans.append(rec)
            if L == 16:
                for j, pair in enumerate(both):
                    for d, (pts, parts, _) in zip((-1, 0), pair):
                        samples.append(dict(L=L,
                            mode=mode,
                            t=s * j,
                            sign=s,
                            d=d,
                            free=None if parts is None else len(parts),
                            cells=' '.join((f'{x}.{y}.{c}' for x, y, c in sorted(pts)))))
            if mid is None:
                assert mode == 1 and div is None
                continue
            assert mode == 2 and div > mid
            finish = mid
            while (finish + 1, dict(times)[mid]) in times:
                finish += 1
            P, Q = [parts for _, parts, _ in both[mid]]
            best, align = bestalign(P, Q, L)
            # Count how many distinct leftovers are produced in either original frame.
            lefts = set()
            rights = set()
            outputs = [len(parts) for _, parts, _ in both[div]]
            for g, dx, dy, R in sorted(align, key=lambda a: a[:3]):
                lefts.add(P - R)
                rights.add(frozenset((p for p in Q if mov(p, L, dx, dy, g) not in P)))
                assert len(P - R) == len(R - P) == 1
                lp, = P - R
                rp, = R - P
                assert norm(lp, L) == norm(rp, L)
                shifts = {(a - x, b - y) for x, y, c in lp for a, b, h in rp if c == h and mov(lp, L, a - x, b - y) == rp}
                # Hold all common packets fixed. Replace the remaining one by its counterpart.
                changed = frozenset().union(*P & R, rp)
                result, dec = propagate(changed, L, mode, s, div - mid, lib)
                assert len(dec) == outputs[1] and result == mov(both[div][1][0], L, dx, dy, g)
                aligns.append(dict(L=L,
                    sign=s,
                    g=g,
                    dx=dx,
                    dy=dy,
                    matched=best,
                    unmatched_source=sorted(lp),
                    unmatched_target=sorted(rp),
                    translation_only=int(bool(shifts)),
                    new_output=len(dec)))
            rec.update(new_time=mid * s,
                separation_time=div * s,
                end_of_first_flight=finish * s,
                initial_matches=len(P & Q),
                best_matches=best,
                alignments=len(align),
                unmatched_left=len(lefts),
                unmatched_right=len(rights),
                phase_minus_out=outputs[0],
                phase_zero_out=outputs[1])
            for d, (pts, parts, _) in zip((-1, 0), both[mid]):
                pool = sorted(parts, key=lambda p: sorted(p))
                for r in range(len(pool) + 1):
                    for ids in itertools.combinations(range(len(pool)), r):
                        sub = frozenset().union(*(pool[i] for i in ids))
                        result, dec = propagate(sub, L, mode, s, div - mid, lib)
                        assert dec is not None and len(dec) == r - (1 + d) * int(r == len(pool))
                        controls.append(dict(L=L, sign=s, d=d, subset=''.join((str(i) for i in ids)), kept=r, out=len(dec)))
            for j in range(mid, finish + 1):
                for outcome, (pts, _, _) in zip(outputs, both[j]):
                    yield (L, s, j, outcome, features(pts, L))
            # Historical values used for validation only.
            assert (mid, div) == ((8, L // 2 + 9) if s == 1 else (L - 3, 3 * (L // 2) - 2))
            assert outputs == [3, 2]
            if s == 1:
                for d, (pts, _, _) in zip((-1, 0), both[mid]):
                    assert pts == frozenset((((x + i * u) % L, y % L, c) for x, y, u in [(2, 0, 1), (-2, -2, -1), (2 + 2 * d, -2, 1)] for i, c in enumerate((1, 3, 2))))
    write(out / 'reverse.csv', reverse)
    write(out / 'scans.csv', scans)
    write(out / 'controls.csv', controls)
    write(out / 'alignments.csv', aligns)
    write(out / 'sample16.csv', samples)
    print(len(scans), sum((row['frames'] for row in scans)), len(controls), len(aligns))
    print(Counter(((row['mode'], row['free_counts'], row['best_matches'], row['alignments'], row['unmatched_left'], row['unmatched_right']) for row in scans)))

def main(out):
    # Candidates are the pair features present at any training frame, labelled by the future output count.
    # Enumerate absent values as zero, learn training ranges, check unseen sizes.
    obs = list(run(out))
    train = [(d, f) for L, s, j, d, f in obs if L == 16 and s > 0]
    test = [(d, f) for L, s, j, d, f in obs if L != 16 or s < 0]
    keys = set().union(*(set(f) for d, f in train))
    fits = []
    higher, lower = sorted({d for d, f in train}, reverse=True)
    for key in sorted(keys):
        a, b = [sorted(set((f[key] for d, f in train if d == target))) for target in (higher, lower)]
        if max(a) < min(b) or max(b) < min(a):
            cut = (max(a) + min(b)) / 2 if max(a) < min(b) else (max(b) + min(a)) / 2
            bad = sum((((f[key] < cut) == (max(a) < min(b))) != (d == higher) for d, f in test))
            fits.append(dict(dmin=key[0],
                dmax=key[1],
                colour1=key[2],
                colour2=key[3],
                counts_for_high=a,
                counts_for_low=b,
                cut=cut,
                train=len(train),
                test=len(test),
                errors=bad))
    write(out / 'features.csv', fits)
    print(len(train), len(test), len(fits), sum((f['errors'] == 0 for f in fits)))
if __name__ == '__main__':
    main(Path(sys.argv[1] if len(sys.argv) > 1 else '.'))

"""Enumerate sitewise factors of the 16-letter D, Q and QD dynamics."""

from collections import Counter
import itertools as it
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
import rings as R

if not __debug__:
    raise RuntimeError("Enable assertions")

LETTERS = range(16)
PAIRS = tuple(it.combinations(LETTERS, 2))


def norm(values):
    """Canonical numbers assigned in order of first occurrence."""
    index = {}
    return tuple(index.setdefault(i, len(index)) for i in values)


def partitions(n, prefix=()):
    if len(prefix) == n:
        yield prefix
        return
    for v in range(max(prefix, default=-1) + 2):
        yield from partitions(n, prefix + (v,))


def blocks(labels):
    return [R.out([j for j, x in enumerate(labels) if x == v])
            for v in range(max(labels) + 1)]


def vacuum(labels):
    return labels.count(labels[0]) == 1


def project(a, b):
    return norm((a[(x & 1) + ((x & 4) >> 1)], b[((x & 2) >> 1) + ((x & 8) >> 2)])
                for x in LETTERS)


def ok(labels, rows):
    """Equal projected arguments must produce equal projected results."""
    lookup = {}
    for xs, result in rows:
        key = tuple(labels[i] for i in xs)
        y = labels[result]
        if lookup.setdefault(key, y) != y:
            return False
    return True


def action(x, sign):
    if sign > 0:
        return R.Q(R.D(x, 1), 1)
    return R.D(R.Q(x, -1), -1)


def tab_funcs(rows):
    # Unary substitutions with all other arguments held fixed.
    tables = {}
    for ctx, result in rows:
        for i, v in enumerate(ctx):
            key = i, ctx[:i] + ctx[i+1:]
            tables.setdefault(key, [None] * 16)[v] = result
    return tuple(sorted(set(map(tuple, tables.values()))))


def gen_congr(rows):
    """Find all congruences via the 120 single-pair generators and joins."""
    funcs = tab_funcs(rows)

    def closure(p):
        p = list(p)
        while True:
            stable = True
            for i, j in PAIRS:
                if p[i] != p[j]:
                    continue
                for f in funcs:
                    a, b = p[f[i]], p[f[j]]
                    if a != b:
                        stable = False
                        p = [a if x == b else x for x in p]
            if stable:
                return norm(p)

    def join(a, b):
        p = list(a)
        for i, j in PAIRS:
            if b[i] == b[j] and p[i] != p[j]:
                u, v = p[i], p[j]
                p = [u if z == v else z for z in p]
        return norm(p)

    starts = set()
    for i, j in PAIRS:
        p = list(LETTERS)
        p[i] = j
        starts.add(closure(p))
    classes = {tuple(LETTERS)}
    for p in starts:
        classes |= {join(q, p) for q in classes}
    assert all(ok(p, rows) for p in classes)
    return sorted(classes)


def core():
    parts = list(partitions(4))
    products = sorted(project(a, b) for a, b in it.product(parts, repeat=2))
    assert len(set(products)) == len(products)
    ans = {}
    for s in (1, -1):
        # The central outputs sample every possible local neighbourhood.
        rows_q = [(w, R.Q(w, s)[0]) for w in it.product(LETTERS, repeat=2)]
        rows_d = [(w, R.D(w, s)[1]) for w in it.product(LETTERS, repeat=3)]
        rows_f = [(w, action(w, s)[1 if s == 1 else 2])
                  for w in it.product(LETTERS, repeat=4)]
        keep_q = gen_congr(rows_q)
        keep_f = gen_congr(rows_f)
        keep_both = [p for p in keep_q if ok(p, rows_d)]
        assert products == keep_q and keep_both == keep_f
        assert all(action(action(w, s), -s) == w for w, _ in rows_f)
        ans[str(s)] = dict(Q=len(keep_q), D_and_Q=len(keep_both), F=len(keep_f),
                           joint_partitions=[blocks(p) for p in keep_both],
                           with_singleton_vacuum=sum(map(vacuum, keep_both)),
                           Q_with_singleton_vacuum=sum(map(vacuum, keep_q)))
    assert ans['1'] == ans['-1']
    return ans, keep_both


def cycles_fixed_n(universal):
    ans = {}
    for size in (2, 3):
        for s in (1, -1):
            rows = [(w, action(w, s)[0]) for w in it.product(LETTERS, repeat=size)]
            classes = gen_congr(rows)
            key = f'n={size} sign={s}'
            sizes = Counter(max(p) + 1 for p in classes)
            ans[key] = dict(count=len(classes), by_alphabet_size=dict(sorted(sizes.items())),
                            singleton_vacuum=sum(map(vacuum, classes)))
            if size == 3:
                assert classes == universal
                ans[key]['partitions'] = [blocks(p) for p in classes]
    return ans


def d_only():
    """Enumerate both branches, with the two catalyst directions checked."""
    cats = frozenset(i for i in LETTERS if i & 3 == 3)
    noncat = frozenset(LETTERS) - cats
    rules = [d for s in (1, -1) for d, _ in R.tables[s]]
    assert R.inv(R.dr) == R.dl
    for s in (1, -1):
        for x, y, z in it.product(LETTERS, repeat=3):
            # Two active neighbours cancel. One acts with dr or dl.
            pulse = R.dr if x in cats else R.dl
            if s < 0:
                pulse = R.inv(pulse)
            target = pulse.get(y, y) if (x in cats) != (z in cats) else y
            assert R.D((x, y, z), s)[1] == target

    def orbits(xs):
        # For a partition invariant under dr, a chosen block forces its orbit.
        if not xs:
            yield ()
            return
        x = min(xs)
        for t in range(len(xs)):
            for others in it.combinations(sorted(xs - {x}), t):
                block = frozenset((x,) + others)
                used = frozenset()
                parts = []
                for _ in range(4):
                    if block in parts or block & used:
                        break
                    parts.append(block)
                    used |= block
                    block = frozenset(R.dr.get(k, k) for k in block)
                if block == parts[0]:
                    for more in orbits(xs - used):
                        yield tuple(parts) + more

    fixed = [i for i in LETTERS if i not in R.dr]
    units = [frozenset({i}) for i in fixed]
    for i in LETTERS:
        if i in R.dr and not any(i in u for u in units):
            c = {i}
            while R.dr[i] not in c:
                i = R.dr[i]
                c.add(i)
            units.append(frozenset(c))
    unit_index = tuple(next(j for j, u in enumerate(units) if i in u) for i in LETTERS)
    hidden = hidden_vac = visible = visible_vac = 0
    for p in partitions(len(units)):
        q = tuple(p[i] for i in unit_index)
        if {q[x] for x in cats}.isdisjoint(q[x] for x in noncat):
            continue
        assert all(q[x] == q[d.get(x, x)] for d in rules for x in LETTERS)
        hidden += 1
        hidden_vac += vacuum(q)
    for parts in orbits(noncat):
        for p in partitions(len(cats)):
            q = [None] * 16
            for j, block in enumerate(parts):
                for i in block:
                    q[i] = j
            for i, j in zip(sorted(cats), p):
                q[i] = len(parts) + j
            assert all(ok(q, [((x,), d.get(x, x)) for x in LETTERS]) for d in rules)
            visible += 1
            visible_vac += vacuum(q)
    bell = {k: sum(1 for _ in partitions(k)) for k in (4, 5, 6, 9, 10)}
    assert visible == (bell[6] + 4*bell[5] + 10*bell[4]) * bell[4]
    assert hidden == bell[10] - bell[6]*bell[4]
    assert hidden_vac == bell[9] - bell[5]*bell[4]
    return dict(catalyst_visible=visible, catalyst_hidden=hidden, total=visible+hidden,
                singleton_vacuum=visible_vac+hidden_vac)


def tag(x):
    return (x & (x >> 2) & 3).bit_count()


def probe(universal):
    """Verify hidden tags and an observable that separates all visible classes."""
    middle, = [p for p in universal if 1 < len(set(p)) < 16]
    assert vacuum(middle)
    for x in LETTERS:
        assert middle.count(middle[x]) == 2**((x & 3).bit_count())
        for s in (1, -1):
            for d, _ in R.tables[s]:
                assert tag(d.get(x, x)) == tag(x)
    for s in (1, -1):
        for w in it.product(LETTERS, repeat=3):
            assert sum(map(tag, w)) == sum(map(tag, R.Q(w, s)))

    times = (2, 3, 4, 5)
    ans = dict(context='z03', times=times, classes=blocks(middle))
    for s in (1, -1):
        codes = []
        for x in LETTERS:
            w = x, 0, 3
            bits = ''
            for t in range(1, max(times) + 1):
                w = action(w, s)
                if t in times:
                    bits += str(sum(map(bool, w)) % 2)
            codes.append(bits)
        assert norm(codes) == middle
        assert 2 ** (len(times) - 1) < len(set(codes))
        ans[str(s)] = {block: codes[int(block[0], 16)] for block in blocks(middle)}
    return ans


if __name__ == '__main__':
    joint, universal = core()
    data = dict(joint=joint, F_indexed_short_rings=cycles_fixed_n(universal),
                D_only=d_only(), parity_of_nonempty=probe(universal))
    print(json.dumps(data, indent=2))

"""Exact B- span intersections and exhaustive unweighted profile comparisons.

Usage: python3 -B pairs.py PATH_TO_ECHO_BASE results/orbits.csv OUTPUT_DIR
Requires kernel.py. Reads the fixed flags only, without a fit or a BBN call.
"""
import hashlib
import sys
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, lcm
from pathlib import Path
import kernel as K

N = K.N
ORBIT_SHA = 'c7682fc2ccb705d359d12709c412024e977561997887c28ad8c9962788515766'


def rank(vectors):
    """Rank by sparse forward elimination, also for arbitrary matrix width."""
    pivots = {}
    for row in vectors:
        q = [F(x) for x in row]
        for j, x in enumerate(q):
            if not x:
                continue
            if j not in pivots:
                pivots[j] = [z / x for z in q]
                break
            for i, z in enumerate(pivots[j]):
                if z:
                    q[i] -= x * z
    return len(pivots)


def normalize(v):
    """Primitive representative of a line, used only to count distinct directions."""
    d = lcm(*(F(x).denominator for x in v))
    a = [int(d * x) for x in v]
    g = gcd(*a)
    sign = 1 if next(x for x in a if x) > 0 else -1
    return tuple(sign * x // g for x in a)


def profiles(file):
    assert hashlib.sha256(file.read_bytes()).hexdigest() == ORBIT_SHA
    points = {}
    for r in K.rows(file):
        if (r['word'], r['sign']) != ('B', '-1'):
            continue
        p, c, j = (int(r[k]) for k in ('port', 'color', 'j'))
        v = tuple(int(r[f'g{i}']) for i in range(N))
        assert set(v) <= {0, 1} and (p, c, j) not in points
        points[p, c, j] = v
    assert set(points) == set(product(range(N), [1, 2, 3], range(1, 9)))
    raw, avg = defaultdict(list), defaultdict(list)
    by_start = defaultdict(list)
    for (p, c, j), v in points.items():
        if p and c == 1:
            assert v == points[0, 1, j]
            continue
        raw[v].append((p, c, j))
        by_start[p, c].append(v)
    for start, window in by_start.items():
        assert len(window) == 8
        v = tuple(F(sum(col), 8) for col in zip(*window))
        avg[v].append(start)
    assert len(by_start) == 49 and len(raw) == 31 and len(avg) == 29
    assert not any(next(iter(raw))) and all(any(v) for v in avg)
    return [('step', raw), ('mean8', avg)]


def certificate(out, label, title, basis):
    for row in basis:
        out.append(dict(sample=label, space=title, **K.vec(normalize(row))))


def witness(keys):
    return ' '.join(map(str, keys))


def compare(M, label, groups, out):
    is_step = label == 'step'
    names = {v: (f'M{i:02d}' if is_step else f'A{i+1:02d}') for i, v in enumerate(groups)}
    inverse = {code: v for v, code in names.items()}
    images = {k: {v: tuple(K.apply(M[k], v)) for v in groups} for k in ('B', 'C')}
    for v, starts in groups.items():
        out['pair_profiles'].append(dict(
            sample=label, ID=names[v], count=len(starts), first=witness(starts[0]),
            ker_B=int(any(v) and not any(images['B'][v])),
            ker_C=int(any(v) and not any(images['C'][v])), **K.vec(v)))
    # U = span{g}. The annihilator of U is the right kernel of the rows g.
    annihilator = K.solve(groups)[0]
    u_dim = N - len(annihilator)
    cert = out['pair_certificates']
    certificate(cert, label, 'annihilator_U', annihilator)
    if is_step:
        assert u_dim == 22 and all(v[5] == 0 and v[17] == v[20] for v in groups)
    else:
        assert u_dim == 21

    tests = ['all', 'nonzero'] + (['same_j', 'same_start'] if is_step else [])
    pairs = []
    for u, v in combinations(groups, 2):
        # No rescaling and no synthetic zero vector. Compare distinct observed profiles.
        w = tuple(K.minus(v, u))
        if next(x for x in w if x) < 0:
            u, v = v, u
            w = tuple(-x for x in w)
        match = {k: images[k][u] == images[k][v] for k in ('B', 'C')}
        assert not match['C'] or match['B']
        counted = {'all': len(groups[u]) * len(groups[v]),
                   'nonzero': len(groups[u]) * len(groups[v]) if any(u) and any(v) else 0}
        joint = []
        if is_step:
            joint = [(a, b) for a, b in product(groups[v], groups[u]) if a[-1] == b[-1]]
            counted['same_j'] = len(joint)
            counted['same_start'] = sum(a[:2] == b[:2] for a, b in product(groups[v], groups[u]))
        pairs.append((w, match, counted))
        if not match['B']:
            continue
        assert not any(K.apply(M['B'], w))
        assert (not any(K.apply(M['C'], w))) == match['C']
        if match['C']:
            assert all(x == 0 or a == b for x, a, b in zip(w, M['E'], M['nb']))
        if is_step and not match['C']:
            assert names[v] == 'M14' and not any(images['C'][u])
            assert names[u] in {'M00', 'M08', 'M17', 'M18', 'M22', 'M30'}
            assert {key: z for key, z in zip(M['keys'], images['C'][v]) if z} == {
                ('1111', 2): 1, ('1111', 3): -1, ('1111', 4): -1, ('1111', 5): 1}
            if joint:
                assert names[u] == 'M08' and all(a[-1] == 8 for a, b in joint)
        a, b = joint[0] if joint else (groups[v][0], groups[u][0])
        out['pair_hits'].append(dict(
            sample=label, left=names[v], right=names[u], left_input=witness(a), right_input=witness(b),
            ker_C=int(match['C']), multiplicity=counted['all'], same_j=counted.get('same_j', ''),
            same_start=counted.get('same_start', ''), **K.vec(w)))

    for k in ('B', 'C'):
        # Two independent identities for dim(U intersect ker K).
        intersection = K.solve(annihilator + M[k])[0]
        assert len(intersection) == u_dim - rank(images[k].values())
        assert all(not any(K.apply(M[k], x)) for x in intersection)
        certificate(cert, label, 'U_intersect_ker_' + k, intersection)
        for test in tests:
            eligible = [(w, m, counts[test]) for w, m, counts in pairs if counts[test]]
            hits = [(w, n) for w, m, n in eligible if m[k]]
            diffs = [w for w, n in hits]
            if test == 'all':
                selected = []
                for w in diffs:
                    if rank(selected + [w]) > len(selected):
                        selected.append(w)
                assert len(selected) == rank(diffs)
                for w in selected:
                    cert.append(dict(sample=label, space='pair_span_' + k, **K.vec(w)))
            out['pair_summary'].append(dict(
                sample=label, operator=k, restriction=test, profiles=len(groups), dim_U=u_dim,
                dim_kernel=len(M['ks'][k]), dim_intersect=len(intersection),
                total=len(eligible), hits=len(hits), distinct_up_to_sign=len({tuple(w) for w in diffs}),
                directions=len({normalize(w) for w in diffs}), rank_differences=rank(diffs),
                physical_total=sum(n for w, m, n in eligible), physical_hits=sum(n for w, n in hits)))
    if is_step:
        assert tuple(K.minus(inverse['M14'], inverse['M08'])) == tuple(int(i in (1, 6, 7, 12)) for i in range(N))


def main(base, source, dst):
    M = K.build(base, 'B', -1)
    out = defaultdict(list)
    for label, groups in profiles(source):
        compare(M, label, groups, out)
    expected = [(12, 32, 27, 8), (8, 26, 21, 7), (11, 12, 9, 6), (7, 9, 6, 4)]
    fields = ('dim_intersect', 'hits', 'directions', 'rank_differences')
    actual = [tuple(r[f] for f in fields) for r in out['pair_summary'] if r['restriction'] == 'all']
    assert actual == expected, actual
    dst.mkdir(parents=True, exist_ok=True)
    for name, data in out.items():
        K.save(dst / (name + '.csv'), data)
    print('Exact B- (intersection, pair hits, lines, pair rank):', actual)


if __name__ == '__main__':
    if not __debug__ or len(sys.argv) != 4:
        sys.exit('Usage: python3 -B pairs.py PATH_TO_ECHO_BASE ORBITS_CSV OUTPUT_DIR')
    main(*map(Path, sys.argv[1:]))

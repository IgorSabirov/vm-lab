"""B- exact bounds conditional on Bg=0 in the one-event readout.

Usage: python3 -B box.py PATH_TO_ECHO_BASE ORBITS_CSV HISTORIES_CSV OUTPUT_DIR
Requires kernel.py and the standard library. Does not call a BBN solver.
"""
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import kernel as K

N = K.N
WINDOW = 8
COUNT = N * WINDOW
M14 = tuple(int(i in (1, 6, 7, 12, 17, 20)) for i in range(N))


def corners(d, active):
    """Box intersected with a single homogeneous equation: at most one free coordinate."""
    if not active:
        return [()]
    solutions = set()
    for k in active:
        fixed = [i for i in active if i != k]
        for bound in product((0, 1), repeat=len(fixed)):
            values = dict(zip(fixed, bound))
            values[k] = Q(-sum(x * d[i] for i, x in values.items()), d[k])
            if 0 <= values[k] <= 1:
                solutions.add(tuple((i, values[i]) for i in active))
    return sorted(solutions)


def enumerate_hulls(M):
    d = K.minus(M['nb'], M['E'])
    free = [i for i, x in enumerate(d) if not x]
    assert len(free) == 8
    blocks = defaultdict(list)
    for i, motif in enumerate(M['m']):
        if d[i]:
            blocks[motif].append(i)
    factor = 2 ** len(free)
    groups = defaultdict(list)
    vertices = []
    for pieces in product(*(corners(d, active) for active in blocks.values())):
        sparse = dict(pair for piece in pieces for pair in piece)
        v = tuple(sparse.get(i, 0) for i in range(N))
        assert not any(K.apply(M['B'], v))
        z = tuple(K.apply(M['C'], v))
        groups[z].append(v)
        vertices.append(v)

    classes, masks = [], {}
    for z, choices in groups.items():
        v = min(choices)
        a, b, c = v[6], v[3], v[4]
        tag = f'V{a}{2*b}{2*c}'
        assert all(x in (0, 1) for x in (a, 2*b, 2*c))
        rep = {1: a, 6: a, 3: b, 8: 2*b, 4: c, 22: 2*c}
        assert v == tuple(rep.get(i, 0) for i in range(N))
        masks[tag] = v
        binary = sum(all(x in (0, 1) for x in w) for w in choices) * factor
        classes.append(dict(vertex=tag, a=a, b=b, c=c, count_vertices=factor*len(choices),
                            count_binary=binary, **K.vec(v)))
    assert set(masks) == {f'V{i}{j}{k}' for i, j, k in product((0, 1), repeat=3)}
    assert sum(c['count_vertices'] for c in classes) == 3072
    assert {c['vertex']: c['count_binary'] for c in classes if c['count_binary']} == {
        'V000': 512, 'V100': 256}
    assert K.apply(M['C'], masks['V100']) == K.apply(M['C'], M14)
    forced = [i for i, x in enumerate(d) if x and not any(v[i] for v in vertices)]
    assert forced == [2, 5, 9, 10, 13, 14, 15, 19, 23]
    return masks, sorted(classes, key=lambda c: c['vertex']), forced


def convex_check(M, orbits, forced):
    """Necessary support test for nonnegative mixtures of realized step profiles."""
    unique = {}
    for row in K.rows(orbits):
        if row['word'] == 'B' and row['sign'] == '-1':
            v = tuple(int(row[f'g{i}']) for i in range(N))
            unique.setdefault(v, f'M{len(unique):02d}')
    assert len(unique) == 31 and unique[M14] == 'M14' and unique[(0,)*N] == 'M00'
    rows = []
    for v, name in unique.items():
        rejected = [i for i in forced if v[i]]
        if not rejected:
            assert all(not v[i] for i in (0, 3, 8, 4, 22))
        rows.append(dict(ID=name, allowed_support=int(not rejected),
                         forced_violations=' '.join(map(str, rejected)), **K.vec(v)))
    assert sum(r['allowed_support'] for r in rows) == 13
    return rows


def histories(path):
    # D5 is the individual D/H ratio multiplied by 10^5.
    out = defaultdict(dict)
    for r in K.rows(path):
        f, key = Q(r['F']), (float(r['t']), int(r['E']))
        assert key not in out[f] and (r['q'], r['n'], r['scheme']) == ('800', '801', 'A')
        y = tuple(Q(r[col]) for col in ('D5', 'nD', 'nH'))
        assert min(y) > 0 and abs(y[0] - 100000*y[1]/y[2]) < Q(1, 10**10)
        out[f][key] = y
    assert set(out[0]) == {(0, 0)}
    ref = out[0][0, 0]
    for data in out.values():
        data[0, 0] = ref
    return out


def distribution(M, v):
    weights = Counter()
    for t, motif, _ in M['t']:
        for i, m in enumerate(M['m']):
            if m == motif:
                weights[float(t), M['E'][i]] += 1-v[i]
                weights[float(t), M['nb'][i]] += v[i]
    weights[0, 0] = COUNT - sum(weights.values())
    assert min(weights.values()) >= 0 and sum(weights.values()) == COUNT
    return {k: x for k, x in weights.items() if x}


def aggregate(data, weights, f):
    s = [sum(w * data[k if f else (0, 0)][i] for k, w in weights.items()) for i in range(3)]
    return s[0]/COUNT, 100000*s[1]/s[2]


def main(base, orbits, history_file, out):
    M = K.build(base, 'B', -1)
    masks, classes, forced = enumerate_hulls(M)
    mixtures = convex_check(M, orbits, forced)
    weights = {tag: distribution(M, v) for tag, v in sorted(masks.items())}
    assert weights['V100'] == distribution(M, M14)
    assert len({tuple(sorted(w.items())) for w in weights.values()}) == 8
    histories_by_f = histories(history_file)
    detail, summary = [], []
    for f, data in sorted(histories_by_f.items()):
        ref, pooled_ref = aggregate(data, weights['V000'], f)
        contrast, pooled = {}, {}
        for tag, w in weights.items():
            d, p = aggregate(data, w, f)
            contrast[tag] = d/ref - 1
            pooled[tag] = p/pooled_ref - 1
            detail.append(dict(F=float(f), vertex=tag, D5=float(d), pooled_D5=float(p),
                               rel=float(contrast[tag]), pooled=float(pooled[tag])))
        # A direct check of the affine contrast identity at every corner.
        for tag, value in contrast.items():
            a, b, c = map(int, tag[1:])
            assert value == a*contrast['V100'] + b*contrast['V010'] + c*contrast['V001']
        maximum = max(contrast, key=lambda t: abs(contrast[t]))
        pooled_max = max(pooled, key=lambda t: abs(pooled[t]))
        summary.append(dict(F=float(f), binary_abs=float(abs(contrast['V100'])),
                            continuous_abs=float(abs(contrast[maximum])), arg=maximum,
                            minimum=float(min(contrast.values())), maximum=float(max(contrast.values())),
                            binary_pooled_abs=float(abs(pooled['V100'])),
                            continuous_pooled_abs=float(abs(pooled[pooled_max])), pooled_arg=pooled_max))
    out.mkdir(parents=True, exist_ok=True)
    for name, table in [('box_classes', classes), ('box_mixtures', mixtures),
                        ('box_values', detail), ('box_summary', summary)]:
        K.save(out / (name + '.csv'), table)
    print('B- binary masks: 512 + 256. Continuous vertices: 3072, distinct histograms: 8.')
    print('Largest absolute contrasts on the supplied F grid:',
          max(s['binary_abs'] for s in summary), max(s['continuous_abs'] for s in summary))


if __name__ == '__main__':
    if not __debug__ or len(sys.argv) != 5:
        sys.exit('Usage: python3 -B box.py PATH_TO_ECHO_BASE ORBITS_CSV HISTORIES_CSV OUTPUT_DIR')
    main(*map(Path, sys.argv[1:]))

"""Transport of occupied R130 groups. Python >=3.10 standard library."""
import itertools as it
from collections import Counter
import json
from pathlib import Path
from hashlib import sha256
import r130_reference as r

BASE = Path(__file__).resolve().parent
EPS = (1, -1)
MASK = (5, 10)
AB = ((0, 1, 4, 5), (0, 2, 8, 10))
T = tuple(tuple(ab.index(c & mask) for c in range(16)) for ab, mask in zip(AB, MASK))
SPLIT = {3:(1,2), 12:(8,4)}
MERGE = {p:c for c,p in SPLIT.items()}


def check_names(x, y):
    # Avoid hashing all subtrees of long-lived vertex names
    assert len(x)==len(y)
    k = y.index(x[0])
    assert x==y[k:]+y[:k]


def I_route(x, src, cnt):
    # src is the initial vertex index for each port. -1 is an empty port.
    w = r.word(x)
    n = len(w)
    outgoing = r.interact(x, EPS)
    starts = {i for i in range(n) if (w[i],w[(i+1)%n]) in MERGE}
    ends = {(i+1)%n for i in starts}
    i = next(j for j in range(n) if j not in ends)
    route = []
    for j in range(i, i+n):
        k = j % n
        if k in ends:
            continue
        if k in starts:
            a,b = src[k],src[(k+1)%n]
            assert all((l<0) != (m<0) for l,m in zip(a,b))
            route.append(tuple(max(l,m) for l,m in zip(a,b)))
            cnt['merge'] += 1
        elif w[k] in SPLIT:
            for p in SPLIT[w[k]]:
                route.append(tuple(t if p&m else -1 for t,m in zip(src[k],MASK)))
            cnt['split'] += 1
        else:
            route.append(src[k])
    assert len(route)==len(outgoing)
    return outgoing,route


def Q_route(x, src, inv):
    t = r.transport(x, 2, inv)
    if inv:
        return t, [(a[0],b[1]) for a,b in zip(src, src[1:]+src[:1])]
    return t, [(b[0],a[1]) for a,b in zip(src, src[1:]+src[:1])]


def check(x, d, stats, matrix):
    src = [(i if c&5 else -1, i if c&10 else -1) for i,(_,c) in enumerate(x)]
    if d==1:
        tmp, route = I_route(x, src, stats)
        y, dst = Q_route(tmp, route, False)
        check_names(x,r.backward(y,EPS))
    else:
        tmp, route = Q_route(x, src, True)
        y, dst = I_route(tmp, route, stats)
        check_names(x,r.forward(y,EPS))
    for p in (0,1):
        assert sorted(a[p] for a in dst if a[p] >= 0)==[a[p] for a in src if a[p]>=0]
        projected = []
        for (_,c),a in zip(y,dst):
            old = a[p]
            if old < 0:
                assert T[p][c]==0
                continue
            u, v = T[p][x[old][1]], T[p][c]
            assert v
            projected.append(old)
            matrix[p][u-1][v-1] += 1
        if projected:
            k = projected.index(min(projected))
            assert projected[k:] + projected[:k] == sorted(projected)
    stats['steps'] += 1
    stats['max_length'] = max(stats['max_length'], len(x), len(y))
    return y


def samples(words, steps):
    out = {}
    for d in (1,-1):
        stats = Counter(split=0,merge=0)
        matrix = [[[0]*3 for _ in range(3)] for _ in range(2)]
        for w in words:
            x = r.named(w)
            for _ in range(steps):
                x = check(x, d, stats, matrix)
        assert all(mat[i][j]==0 for mat in matrix for i,j in it.permutations(range(3),2))
        out[str(d)] = dict(stats, transitions=dict(zip(('A','B'),matrix)))
    return dict(starts=len(words), each_direction=steps, results=out)


def permuted(x,perm):
    return tuple((u,perm[c]) for u,c in x)


def commute():
    # Exhaustive after the factorization proof in RING.md.
    candidates = [tuple(a[T[0][s]] | b[T[1][s]] for s in range(16))
                  for a in it.permutations(AB[0]) for b in it.permutations(AB[1])]
    levels = [len(candidates)]
    witnesses = {}
    for n in range(1,4):
        for w in it.product(range(16), repeat=n):
            if len(candidates)==1:
                break
            x = r.named(w)
            y = r.forward(x, EPS)
            ok = []
            for perm in candidates:
                f = r.forward(permuted(x,perm),EPS)
                g = permuted(y,perm)
                if r.equal(f,g):
                    ok.append(perm)
                else:
                    witnesses[''.join(format(i,'X') for i in perm)] = ''.join(format(i,'X') for i in w)
            candidates = ok
        levels.append(len(candidates))
    assert candidates==[tuple(range(16))]
    return dict(surviving_permutations_after_each_length=levels,
                witnesses=witnesses)


def main():
    if not __debug__:
        raise SystemExit('Do not use -O')
    out = {'reference_sha256':sha256((BASE/'r130_reference.py').read_bytes()).hexdigest(),
           'B_sha256':sha256((BASE/'B.txt').read_bytes()).hexdigest()}
    out['commutation'] = commute()
    print('Symmetry filter',out['commutation']['surviving_permutations_after_each_length'], flush=True)
    small = [w for n in range(1,5) for w in it.product(range(16), repeat=n)]
    assert len(small)==69904
    out['all_lengths_1_4'] = samples(small,1)
    print(out['all_lengths_1_4'],flush=True)
    seeds = [tuple(int(i,16) for i in s) for s in (BASE/'B.txt').read_text().splitlines()]
    assert len(seeds)==len(set(seeds))==12630 and all(len(s)==9 for s in seeds)
    out['B']=samples(seeds,7)
    print(out['B'],flush=True)
    print('PASS')
    print('result.json is written next to run.py')
    (BASE/'result.json').write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')


if __name__ == '__main__':
    main()

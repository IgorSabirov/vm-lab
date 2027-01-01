"""Rebuild all data. Standard library only, Python >= 3.9. Run without -O."""
import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product, combinations
from math import prod
from pathlib import Path

import ToV_Cycle as parent
from dynamics import (HALF, SITES, WEIGHTS, advance, backward, forward, free,
                      linear, links, mul, onsite, rows, transpose, wire)
import windows

HERE = Path(__file__).resolve().parent
ID = tuple(tuple(F(i == j) for j in range(8)) for i in range(8))
DIRECTIONS = ((1,forward,backward),(-1,backward,forward))
SIGNS = tuple(product((-1,1), repeat=4))


def bits(seq):
    return ''.join('+' if x == 1 else '-' for x in seq)


def letters(seq):
    return ''.join(map(str,seq))


def square(x):
    return x*x


def csv_out(path, head):
    fp = path.open('w', newline='', encoding='utf-8')
    wr = csv.writer(fp, lineterminator='\n')
    wr.writerow(head.split())
    return fp,wr


def base(path):
    """External ground truth by direct constraints, independent of transport."""
    P = tuple(permutations(range(3)))
    worlds = tuple(product(range(3),repeat=4))
    observed = defaultdict(lambda: defaultdict(list))
    counts, multiplicity = Counter(), Counter()
    fp,out = csv_out(path,'f0 f1 f2 f3 realization solutions orientation')
    for rules in product(P,repeat=4):
        ok = [x for x in worlds if all(f[x[i]]==x[(i+1)%4]
                                      for i,f in enumerate(rules))]
        k = len(ok)
        counts[k] += 1
        for x,y in combinations(ok,2):
            assert sum(a!=b for a,b in zip(x,y)) == 4
        for x in ok:
            s = tuple(map(wire,rules))
            assert links(rules)==tuple(HALF*v for v in s)
            assert k == (1 if prod(s)==-1 else 3)
            multiplicity[s] += 1
            observed[x][k].append(rules)
            out.writerow([*map(letters,rules),letters(x),k,bits(s)])
            # Simultaneous unused swaps preserve the marked connections.
            flips = [tuple(j if j==v else 3-j-v for j in range(3)) for v in x]
            assert all(wire(g)==-1 for g in flips)
            assert all(parent.compose(f,flips[i]) == parent.compose(flips[(i+1)%4],f)
                       for i,f in enumerate(rules))
    fp.close()
    assert counts == {0:432,1:648,3:216}
    assert multiplicity == {s:81 for s in SIGNS}
    assert len(observed)==81
    pairs = changes = 0
    for x,group in observed.items():
        assert len(group[1])==len(group[3])==8
        for a,b in product(group[1],group[3]):
            pairs += 1
            for i,(f,g) in enumerate(zip(a,b)):
                assert f[x[i]]==g[x[i]]==x[(i+1)%4]
                assert f.index(x[(i+1)%4])==g.index(x[(i+1)%4])==x[i]
            changes += sum(f!=g for f,g in zip(a,b))==1
    assert (pairs,changes)==(5184,2592)
    # All local re-labellings respect the same change of frame.
    for f,g,h in product(P,repeat=3):
        new = parent.compose(h,parent.compose(f,parent.inverse(g)))
        assert wire(new)==wire(h)*wire(f)*wire(g)
    return dict(laws=counts, marked_cases=sum(multiplicity.values()),
                multiplicity_per_sign_pattern=81, pairs=pairs, one_edge_pairs=changes,
                simultaneous_swaps_checked=sum(multiplicity.values()))


def support(path):
    """No clock or source chosen in the equations. Every two-layer sign start."""
    fp,out = csv_out(path,'links solutions older newer direction xi0 xi1 xi2 xi3 norm0 norm1 norm2 norm3 nl30 nl31 nl32 nl33')
    sup = defaultdict(set)
    full = defaultdict(set)
    nl = defaultdict(set)
    first = defaultdict(Counter)
    samples = Counter()
    for s in SIGNS:
        k = 1 if prod(s)==-1 else 3
        for state in product((-1,1),repeat=8):
            left,right = state[:4],state[4:]
            for d,_,_ in DIRECTIONS:
                p,q = (left,right) if d==1 else (right,left)
                a = linear(p,q,s)
                b = linear(q,a,s)
                assert linear(b,a,s)==q and linear(a,q,s)==p
                v = tuple(map(square,b))
                pair = tuple(x+y*y for x,y in zip(v,a))
                sup[k,d].update(v)
                full[k,d].update(pair)
                first[k,d].update(map(square,a))
                samples[k,d] += 1
                # Same two-layer starts, now a nonlinear 1-component motion.
                e = tuple(HALF*t for t in s)
                x,y = tuple((F(t),) for t in p),tuple((F(t),) for t in q)
                x0,y0 = x,y
                for j in (1,2,3):
                    x,y = y,advance(x,y,e,onsite)
                    last = tuple(z[0]**2 for z in y)
                    nl[k,d,j].update(last)
                out.writerow([bits(s),k,bits(left),bits(right),d,*v,*pair,*last])
                for _ in range(3):
                    x,y = advance(y,x,e,onsite),x
                assert (x,y)==(x0,y0)
    fp.close()
    for d,_,_ in DIRECTIONS:
        assert samples[1,d]==samples[3,d]==2048
        assert first[1,d]==first[3,d]
        assert sup[1,d]=={F(1,4),F(9,4)} and sup[3,d]=={0,1,4}
        assert not full[1,d] & full[3,d]
        for k in (1,3):
            assert full[k,d]==full[k,-d]
    for j in (1,2,3):
        for k in (1,3):
            assert nl[k,1,j]==nl[k,-1,j]
    overlap = [len(nl[1,1,j] & nl[3,1,j]) for j in (1,2,3)]
    assert overlap==[3,10,0]
    gap = min(abs(x-y) for x in nl[1,1,3] for y in nl[3,1,3])
    return dict(directed_rows=sum(samples.values()), with_law_multiplicity=81*sum(samples.values()),
                feedback_overlap=overlap, feedback_last_gap=gap,
                feedback_sizes=[[len(nl[k,1,j]) for j in (1,2,3)] for k in (1,3)],
                per_class={str(k):dict(outer_square=sorted(sup[k,1]),
                            pair_norm=sorted(full[k,1])) for k in (1,3)})


def diagonal(m):
    return tuple(m[i][i] for i in range(8))


def unlink(m,offset):
    """External intervention on equal-time correlations, never part of T."""
    c = [list(row) for row in m]
    for i in SITES:
        c[offset+i][offset+(i+2)%4] = 0
    return tuple(map(tuple,c))


def pd(c):
    # Positive definite by exact Schur complements.
    while c:
        if c[0][0] <= 0:
            return False
        c = tuple(tuple(c[i][j]-c[i][0]*c[0][j]/c[0][0] for j in range(1,len(c)))
                  for i in range(1,len(c)))
    return True


def evolve(c, e, force, d, step, undo):
    off = 4 if d==1 else 0
    old = 4-off
    m1 = step(c,e,force)
    m2 = step(m1,e,force)
    m3 = step(m2,e,force)
    assert undo(undo(undo(m3,e,force),e,force),e,force)==c
    # Propagate eight local vectors independently of the Gram implementation.
    if c == ID:
        p,q = (ID[:4],ID[4:]) if d==1 else (ID[4:],ID[:4])
        for stage in (m1,m2,m3):
            p,q = q,advance(p,q,e,force)
            raw = p+q if d==1 else q+p
            assert mul(raw,transpose(raw)) == stage
    cut = unlink(m1,off)
    assert diagonal(cut)==diagonal(m1) and pd(cut)
    assert all(cut[i+off][i+old]==m1[i+off][i+old] for i in SITES)
    repaired = step(cut,e,force)
    # Same input, omit only the on-site force for the next update.
    no_force = step(m2,e,free)
    # Independent intervention: keep the common earlier coefficient on step 3.
    previous = force(m1[off][off])
    frozen = step(m2,e,lambda v: previous)
    def end(m):
        return diagonal(m)[off:off+4]
    return end(m1),end(m2),end(m3),end(repaired),end(no_force),end(frozen),tuple(
           m1[off+i][off+(i+2)%4] for i in SITES)


def stationary(e,force):
    # A distinct correlated initial state for each wiring, not a matched pair.
    g = rows(e,(F(1),)*4,force)
    c = [list(row) for row in ID]
    for i,j in product(SITES,repeat=2):
        c[i][j+4] = c[j+4][i] = HALF*g[i+4][j+4]
    c = tuple(map(tuple,c))
    assert pd(c)
    assert forward(c,e,force)==backward(c,e,force)==c


def gram(path):
    fp,out = csv_out(path,'links solutions rule direction site V1 opposite1 V2 V2_erased b2 V3 V3_no_force effect V3_frozen delta_frozen')
    answer = defaultdict(dict)
    for name,force in [('linear',free),('feedback',onsite)]:
        seen = defaultdict(set)
        for s in SIGNS:
            k = 1 if prod(s)==-1 else 3
            e = tuple(HALF*x for x in s)
            stationary(e,force)
            for d,step,undo in DIRECTIONS:
                r = evolve(ID,e,force,d,step,undo)
                for i,(u,v,w,cut,muted,frozen,corr) in enumerate(zip(*r)):
                    assert abs(corr)==(0 if k==1 else HALF)
                    assert cut==v-(0 if k==1 else F(1,4))
                    seen[k].add((u,v,w,cut,muted,frozen))
                    out.writerow([bits(s),k,name,d,i,u,corr,v,cut,force(v),w,muted,w-muted,frozen,w-frozen])
        for k in (1,3):
            assert len(seen[k])==1
            u,v,w,cut,muted,frozen = next(iter(seen[k]))
            answer[name][k] = dict(V1=u,V2=v,V3=w,V2_erased=cut,b2=force(v),
                                    V3_no_force=muted,effect=w-muted,V3_frozen=frozen,
                                    delta_frozen=w-frozen)
        assert answer[name][3]['V2']-answer[name][1]['V2']==F(1,4)
        assert answer[name][1]['V2_erased']==answer[name][3]['V2_erased']
    fp.close()
    assert answer['feedback'][1]['effect'] < 0 < answer['feedback'][3]['effect']
    assert answer['feedback'][1]['delta_frozen'] < 0 < answer['feedback'][3]['delta_frozen']
    return dict(answer)


def controls():
    n = 0
    c = tuple(tuple(x*(1+i) for x in row) for i,row in enumerate(ID))
    # No matched orientation coupling: use the same unsigned links in either class.
    weights = (F(1,3),F(2,5),F(1,4),F(3,5))
    # Forward and backward start with different diagonal variances.
    for d,step,undo in DIRECTIONS:
        for force in (free,onsite):
            for cut in (None,0,1,2,3):
                w = tuple(0 if i==cut else x for i,x in enumerate(weights))
                by_k = defaultdict(set)
                for s in SIGNS:
                    e = tuple(x*y for x,y in zip(w,s))
                    k = 1 if prod(s)==-1 else 3
                    # For a general start use the same exact forward/inverse tests.
                    m1 = step(c,e,force)
                    m2 = step(m1,e,force)
                    assert undo(undo(m2,e,force),e,force)==c
                    off = 4 if d==1 else 0
                    by_k[k].add(diagonal(m2)[off:off+4])
                    n += 1
                assert len(by_k[1])==len(by_k[3])==1
                a,b = (next(iter(by_k[k])) for k in (1,3))
                assert all(b[i]-a[i]==4*prod(w)*c[j][j] for i in SITES
                           for j in [off+(i+2)%4])
            blind = step(step(c,WEIGHTS,force),WEIGHTS,force)
            assert undo(undo(blind,WEIGHTS,force),WEIGHTS,force)==c
    # Negative control: replace every local action with the trivial representation.
    scalar_blind = {}
    for d,step,undo in DIRECTIONS:
        values = set()
        for s in SIGNS:
            trivial = tuple(HALF*a*a for a in s)
            m = step(step(ID,trivial,onsite),trivial,onsite)
            values.update(diagonal(m)[4:8] if d==1 else diagonal(m)[:4])
        assert len(values)==1
        scalar_blind[d] = values.pop()
    assert scalar_blind[1]==scalar_blind[-1]==F(1775,968)
    # The sign of a local change is less robust than the split in intensity.
    scan = {}
    invalid = []
    for w in (F(1,4),F(2,5),F(49,100),HALF,F(51,100),F(3,5),F(3,4)):
        both = {}
        for k,last in ((1,-w),(3,w)):
            e = (w,w,w,last)
            obs = set()
            for d,step,undo in DIRECTIONS:
                m1 = step(ID,e,onsite)
                m2 = step(m1,e,onsite)
                m3 = step(m2,e,onsite)
                j = 4 if d==1 else 0
                u = m1[j][j]
                frozen = step(m2,e,lambda z: onsite(u))
                assert undo(undo(undo(m3,e,onsite),e,onsite),e,onsite)==ID
                if not pd(unlink(m1,j)):
                    invalid.append([str(w),k,d])
                    assert k==3 and 2*w*w>1
                for i in range(j,j+4):
                    v = m2[i][i]
                    obs.add((v,v-u,m3[i][i]-frozen[i][i]))
            assert len(obs)==1
            both[k]=obs.pop()
        assert both[3][0]-both[1][0] == 4*w**4
        scan[str(w)]=[('+' if x>0 else '-' if x<0 else '0')
                      for j in (1,2) for x in (both[1][j],both[3][j])]
    assert invalid==[["3/4",3,1],["3/4",3,-1]]
    return dict(inadmissible_correlation_erasure=invalid, unequal_weights=weights, unequal_diagonal=list(range(1,9)),
                cut_and_intact_cases=n, trivial_V2=scalar_blind[1],
                signs_dV_1_3_then_delta_frozen_1_3=scan)


def run(directory):
    if not __debug__:
        raise RuntimeError('Assertions required')
    directory.mkdir(exist_ok=True,parents=True)
    data = dict(parent_n3=parent.enumerate_bijections(3,True),
                base=base(directory/'laws.csv'), scalar=support(directory/'starts.csv'),
                local_window=windows.verify(), vector=gram(directory/'correlations.csv'),
                controls=controls())
    data['generated_sha256']={name:hashlib.sha256((directory/name).read_bytes()).hexdigest()
                              for name in ['laws.csv','starts.csv','correlations.csv']}
    def exact(x):
        if isinstance(x,F):
            return x.numerator if x.denominator==1 else str(x)
        raise TypeError(type(x))
    return json.dumps(data,ensure_ascii=False,indent=2,sort_keys=True,default=exact)+'\n'


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=HERE/'generated')
    parser.add_argument('--check',action='store_true')
    args = parser.parse_args()
    result = run(args.out)
    (args.out/'results.json').write_text(result,encoding='utf-8')
    if args.check:
        assert result == (HERE/'results.json').read_text(encoding='utf-8')
    print(result,end='')

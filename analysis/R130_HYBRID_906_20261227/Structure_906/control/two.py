"""Counterfactual with two nonzero port colours. No claim of restriction of L.
Run python3 two.py to print the JSON summary and write two_certificates.csv.
Optionally use --reference /path/to/Hybrid_906.py to verify QI on a named engine.
Port groups are counted by their occupancy. Masks 3 and C are pairs of active
colours. All three bit-strings 5,A,F containing a double bit are excluded,
as are all other vertex masks with either port in colour 3.
"""
from itertools import permutations, product
import argparse, csv, json, importlib.util
from pathlib import Path
from collections import defaultdict, Counter
from functools import lru_cache

A=(1,4)
B=(2,8)
C=(3,6,9,12)
cells=(0,)+A+B+C
def tables():
    for a,b,c in product(permutations(A),permutations(B),permutations(C)):
        t=dict(zip(cells,(0,)+a+b+c))
        yield t,{v:k for k,v in t.items()}

def hx(w):
    return ''.join('%X'%s for s in w)

def canon(w):
    return min(w[i:]+w[:i] for i in range(len(w)))
@lru_cache(None)
def I(w):
    if (w[-1],w[0]) in ((1,2),(8,4)):
        w=w[-1:]+w[:-1]
    out=[]
    i=0
    while i<len(w):
        if w[i:i+2] in ((1,2),(8,4)):
            out.append(w[i]+w[i+1])
            i+=2
        else:
            out.extend({3:(1,2),12:(8,4)}.get(w[i],(w[i],)))
            i+=1
    return tuple(out)
def Q(w,rev=False):
    a,b=(10,5) if rev else (5,10)
    return tuple((x&b)|(y&a) for x,y in zip(w,w[1:]+w[:1]))
@lru_cache(None)
def F(w):
    return Q(I(w))
@lru_cache(None)
def R(w):
    return I(Q(w,True))
def plus(w,t):
    return tuple(map(t.__getitem__,F(w)))
def minus(w,u):
    return R(tuple(map(u.__getitem__,w)))
def history(w,law,n):
    t,u=law
    p=m=w
    out=[]
    for j in range(n):
        p=plus(p,t)
        m=minus(m,u)
        out.extend((len(p),len(m)))
    return tuple(out)
def groups(w):
    return sum(bool(s&5)+bool(s&10) for s in w)
def starts(n,k):
    for length in range(1,n+1):
        for w in product(sorted(cells),repeat=length):
            if groups(w)==k and canon(w)==w: yield w
laws=list(tables())
def classify(words,n):
    D=defaultdict(list)
    for i,law in enumerate(laws):
        D[tuple(history(w,law,n) for w in words)].append(i)
    return list(D.values())
def desc(i):
    t=laws[i][0]
    return hx(tuple(map(t.__getitem__,cells)))
def max_orbit(t):
    # Combined colour pair evolves by either P or S_A x S_B.
    orbits={c:{c,t[c],t[c&5]|t[c&10]} for c in C}
    for _ in range(3):
        orbits={c:set.union(*(orbits[d] for d in orbits[c])) for c in C}
    return max(map(len,orbits.values()))

def check_trajectory(w,t,u,n,ref):
    p=m=w
    if ref:
        zp=zm=ref.named(w)
        def apply(z,p):return tuple((v,p[c]) for v,c in z)
        def fw(z):return apply(ref.forward(z,ref.EPS),t)
        def bw(z):return ref.backward(apply(z,u),ref.EPS)
    for _ in range(n):
        p1,m1=plus(p,t),minus(m,u)
        assert groups(p1)==groups(w)==groups(m1)
        assert canon(minus(p1,u))==canon(p) and canon(plus(m1,t))==canon(m)
        if ref:
            z,r=fw(zp),bw(zm)
            assert ref.equal(bw(z),zp) and ref.equal(fw(r),zm)
            zp,zm=z,r
            assert canon(p1)==canon(ref.word(zp)) and canon(m1)==canon(ref.word(zm))
        p,m=p1,m1

def census(ref=None):
    assert len(laws)==len(set(map(desc,range(len(laws)))))==96
    W2=list(starts(2,2))
    W3=list(starts(2,3))
    D2=classify(W2,4)
    assert len(W2)==18 and Counter(map(len,D2))=={1:88,2:4}
    blind=[g for g in D2 if len(g)==2]
    for i,j in blind:
        t,r=laws[i][0],laws[j][0]
        assert {k for k in cells if t[k]!=r[k]}=={6,9}
        assert t[2]==t[1]*2 and {t[3],t[12]}=={3,12}
    assert len(W3)==16 and len(classify(W3,2))==96
    tiny=((1,3),(1,12))
    assert len(classify(tiny,4))==96
    hard=set(i for g in blind for i in g)
    probe=(4,6)
    singles={g[0] for g in classify([probe],10) if len(g)==1}
    assert len(singles&hard)==4
    # Lower bounds for one starting word with arbitrary length and observation time.
    lb={i:2 if max_orbit(t)>2 else 3 for i,(t,u) in enumerate(laws)}
    identity=[i for i,(t,u) in enumerate(laws) if all(t[c]==c for c in cells)]
    assert len(identity)==1
    lb[identity[0]]=4
    assert Counter(lb.values())=={2:74,3:21,4:1}
    witness={}
    for k,radius in [(2,9),(3,4),(4,3)]:
        for w in starts(3,k):
            rows=[history(w,law,radius) for law in laws]
            candidates={i for i in lb if lb[i]==k and i not in witness}
            for n in range(1,radius+1):
                signatures=[row[:2*n] for row in rows]
                mult=Counter(signatures)
                for i in list(candidates):
                    if mult[signatures[i]]==1:
                        witness[i]=w,n,signatures[i]
                        candidates.remove(i)
        assert all(i in witness for i in lb if lb[i]==k)
    with open(Path(__file__).with_name('two_certificates.csv'),'w',newline='') as h:
        out=csv.writer(h,lineterminator='\n')
        out.writerow(['input','output','max_pair_orbit','min_groups_series','min_groups_single','start_hex','radius','lengths_plus_minus_interleaved'])
        for i,(t,u) in enumerate(laws):
            w,n,sig=witness[i]
            assert groups(w)==lb[i]
            assert sum(history(w,law,n)==sig for law in laws)==1
            check_trajectory(w,t,u,n,ref)
            for w0 in W2+W3+[probe]:
                check_trajectory(w0,t,u,10 if w0==probe else 4,ref)
            out.writerow([hx(cells),desc(i),max_orbit(t),2+(i in hard),lb[i],hx(w),n,' '.join(map(str,sig))])
    return dict(input_order=hx(cells),laws=96,all_2_group_words_N_le_2=len(W2),
                radius4_profile=dict(Counter(map(len,D2))),
                blind_pairs=[[desc(i)for i in g]for g in blind],
                all_3_group_words_N_eq_2=len(W3),radius2_classes=96,
                controls_13_1C_radius4_classes=96,
                control_46_radius10_singletons=len(singles),
                control_46_radius10_min3_among_singletons=sorted(map(desc,singles&hard)),
                minimum_groups_allowing_multiple_experiments={2:88,3:8},
                minimum_groups_per_law_single_experiment=dict(Counter(lb.values())))
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--reference',help='Optional path to the original Hybrid_906.py')
    path=parser.parse_args().reference
    ref=None
    if path:
        spec=importlib.util.spec_from_file_location('original_hybrid',path)
        ref=importlib.util.module_from_spec(spec)
        spec.loader.exec_module(ref)
    print(json.dumps(census(ref),indent=2,sort_keys=True))

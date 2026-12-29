"""Checks on the named reference, and on cyclic masks with the same QI engine."""
from pathlib import Path
from itertools import permutations, product
from collections import Counter
from functools import lru_cache
import json
import Hybrid_906 as H

def table(a,b):
    def rule(s):
        p,x=s&3,s>>2
        e=b if (s&5 and s&10) else a
        return x|((p^(x*e))<<2)
    return tuple(map(rule,range(16)))

def hx(t):
    return ''.join('%X'%s for s in t)

def inv(t):
    return tuple(t.index(i) for i in range(16))

def step(z,t):
    return tuple((u,t[s]) for u,s in H.forward(z,H.EPS))

def undo(z,q):
    return H.backward(tuple((u,q[s])for u,s in z),H.EPS)

T=table(0,1)
assert T==tuple(H.local(i)for i in range(16))
print('Original',hx(T))
for a,b in product(range(2),repeat=2):
    t=table(a,b)
    q=inv(t)
    z0=u=v=H.X(1)
    first_mask=first_name=None
    seq=[]
    for j in range(1,65):
        seq.append(H.hx(u))
        x,y=step(u,t),undo(v,q)
        assert H.equal(undo(x,q),u) and H.equal(step(y,t),v)
        u,v=x,y
        if H.word(u)==(3,) and first_mask is None:first_mask=j
        if H.equal(u,z0) and first_name is None:first_name=j
        assert (H.word(u)==(3,))==(H.word(v)==(3,))
        assert H.equal(u,z0)==H.equal(v,z0)
    if a:
        assert (first_mask,first_name)==((6,6) if b else (12,24))
    else:
        assert first_mask is None
    print('00%d%d'%(a,b),'mask',first_mask,'named',first_name,'words',*seq[:first_mask or 12])

@lru_cache(None)
def f(w):
    return H.word(H.forward(H.named(w),H.EPS))
@lru_cache(None)
def g(w):
    return H.word(H.backward(H.named(w),H.EPS))
def trace(w,t,steps):
    u=v=w
    q=inv(t)
    for _ in range(steps):
        u=tuple(map(t.__getitem__,f(u)))
        v=g(tuple(map(q.__getitem__,v)))
        yield len(u),len(v)

def maps():
    R=(6,7,9,11,13,14,15)
    for r in R:
        off=[k for k in R if k!=r]
        for p in permutations(off):
            t=list(T)
            t[12]=r
            t[r]=3
            for i,j in zip(off,p):t[i]=j
            yield tuple(t)

def portwise():
    A=(1,4,5)
    B=(2,8,10)
    for sa,sb,ca,cb in product(permutations(A),permutations(B),permutations(A),permutations(B)):
        t=[0]*16
        for i,x in enumerate(A):
            t[x]=sa[i]
            for j,y in enumerate(B):
                t[y]=sb[j]
                t[x+y]=ca[i]+cb[j]
        yield tuple(t)
def counts(tables,w,n):
    ref=list(trace(w,T,n))
    c=Counter()
    for t in tables:
        for i,(x,y) in enumerate(zip(trace(w,t,n),ref),1):
            if x!=y:break
            c[i]+=1
    return [c[i]for i in range(1,n+1)]

P=list(portwise())
assert len(set(P))==1296
n=counts(P,(3,),4)
print('factorized, radii 1 to 4',n)
assert n[3]==1 and n[2]>1
L=list(maps())
assert len(set(L))==5040 and all(len(set(t))==16 for t in L)
assert len(set(L)&set(P))==1 and T in L and T in P
for r in (6,7,9,11,13,14,15):
    t=next(t for t in L if t[12]==r)
    assert list(trace((3,),t,200))==list(trace((3,),T,200))
print('X_1 examples with different images of C checked up to |t|=200')
print('X_1 + X_2 (forward) survivors at +7',
      sum(tuple(x for x,y in trace((3,0),t,7))==(3,2,1,2,2,2,3)for t in L))
print('Alternative same diagonal, fixed unequal pairs',
      hx(next(t for t in L if t[12]==15 and t[6]==6)))
m=json.loads(Path('measurements.json').read_text())
parts=Path('probes.txt').read_text().strip().split('mask ')[1:]
for section in parts:
    mask=section.splitlines()[0]
    w=tuple(int(i,16) for i in mask)
    dat=[list(map(int,line.split())) for line in section.splitlines()[2:]]
    assert len(dat)==40
    assert [tuple(row[1:3]) for row in dat]==list(trace(w,T,40))
    joint=counts(L,w,40)
    assert joint==[row[4] for row in dat]
    print('initial',mask,'first solo unique',next((j for j,x,y,c,d in dat if c==1),None),
          'with X_1 radius 4',joint.index(1)+1)
    if mask=='46':
        results=json.loads(Path('recovered.json').read_text())
        assert [row[3]for row in dat[:19]]==results['counts']
        assert results['final_two_radii'][-1]==[19,hx(T)]
        for j,s in results['final_two_radii']:
            t=tuple(int(i,16)for i in s)
            assert list(trace(w,t,j))==[tuple(row)for row in m['46'][:j]]
            print('radius',j,'table',s,'next pair at radius 19',list(trace(w,t,19))[-1])
assert sum(int(line.split()[2])for line in Path('census.txt').read_text().split('plus_rate minus_rate count\n')[1].splitlines())==13063680
print('OK')

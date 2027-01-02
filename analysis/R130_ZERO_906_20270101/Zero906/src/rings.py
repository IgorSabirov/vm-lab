"""Joint ring. A cell stores geometry and the QD word as two hexadecimal digits.
No fit parameters. Cyclic shifts of the entire word represent the same ring.
"""
from itertools import product
from collections import Counter
from fractions import Fraction
import csv
def read(s):return tuple(int(v,16) for v in s)
def out(w):return ''.join(format(v,'X') for v in w)
def mir(x):return ((x&5)<<1)|((x&10)>>1)
dr={}
for z in (0,1):
    c=(2+8*z,1+4*z,9+4*z,6+8*z)
    dr.update(zip(c,c[1:]+c[:1]))
dl={mir(k):mir(v) for k,v in dr.items()}
def inv(d):return {v:k for k,v in d.items()}
tables={1:((dr,-1),(dl,1)),-1:((inv(dl),1),(inv(dr),-1))}
def D(w,s):
    for d,o in tables[s]:
        w=tuple(d.get(x,x) if (w[(i+o)%len(w)]&3)==3 else x for i,x in enumerate(w))
    return w
def Q(w,s=1):return tuple((x&10)|(w[(i+s)%len(w)]&5) for i,x in enumerate(w))
def L(g,s,l):
    if l=='F':return g
    if l=='S':return tuple((x>>2)|((x&3)<<2) for x in g)
    assert l=='G'
    return tuple(((x>>2)|((x&3)<<2))^(x&(12 if s==1 else 3) if x&5 and x&10 else 0) for x in g)
splits={3:(1,2),12:(8,4)}
joins={v:k for k,v in splits.items()}
def I(g,w):
    # No matter or radiation can be erased. I can rewrite one or two vacuum cells.
    p=tuple(x if y==0 else -1 for x,y in zip(g,w))
    h=[];v=[]
    for i,x in enumerate(p):
        pair=x,p[(i+1)%len(p)]
        if x in splits:
            h.extend(splits[x]);v.extend((0,0))
        elif pair in joins:
            h.append(joins[pair]);v.append(0)
        elif (p[i-1],x) not in joins:
            h.append(g[i]);v.append(w[i])
    return tuple(h),tuple(v)
def step(z,s=1,l='G'):
    g,w=z
    assert len(g)==len(w)
    if s==1:
        h,v=I(g,D(w,1))
        return L(Q(h),1,l),Q(v)
    h,v=I(Q(L(g,-1,l),-1),Q(w,-1))
    return h,D(v,-1)
def charge(w):
    m=sum((x&3).bit_count() for x in w)
    r=sum((x>>2).bit_count() for x in w)
    c=sum(int((x&3)==3)*(bool(w[i-1]&1)+bool(w[(i+1)%len(w)]&2)) for i,x in enumerate(w))
    return m,c,r
def obs(z):
    g,w=z
    m,c,r=charge(w)
    return len(g),m,c,r,c-r, sum(bool(x&5) for x in g),sum(bool(x&10) for x in g)
def canonical(z):
    c=tuple(zip(*z))
    return min(c[i:]+c[:i] for i in range(len(c)))
def evolution(gs,ws,n,l='G',s=1,checks=True):
    z=read(gs),read(ws)
    b=obs(z)
    for t in range(n+1):
        a=obs(z)
        if checks:
            assert b[1]==a[1] and b[4:]==a[4:]
        yield (s*t,)+tuple(map(out,z))+a
        if t<n:
            y=step(z,s,l)
            if checks:assert canonical(step(y,-s,l))==canonical(z)
            z=y


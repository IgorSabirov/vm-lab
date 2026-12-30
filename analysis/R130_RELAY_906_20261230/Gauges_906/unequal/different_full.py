"""Run with dense.py. Three different functions on full slices."""
from itertools import product
import dense,csv
dense.law='G'
def sample(z,Q):
    result=0
    for m,i,j in z:
        if i is None:continue
        a=(m&1)+(m>>1&2)
        b=(m>>1&1)+(m>>2&2)
        result|=(Q[i]>>(4*(a-1)+b)&1)<<i
    return result
def observations(w,Q,h):
    x=z=dense.parse(w);p=0;m=0
    for j in range(h):
        p|=sample(x,Q)<<(3*j)
        _,x=dense.step(x,1)
        _,z=dense.step(z,-1)
        m|=sample(z,Q)<<(3*j)
    return p,m
def colours(g):
    for a in product([1,4,5],repeat=3):
        for b in product([2,8,10],repeat=3):
            it=iter(a);jt=iter(b)
            yield ''.join(format((next(it)if int(m,16)&5 else 0)+(next(jt)if int(m,16)&10 else 0),'X') for m in g)
def run(g,Q,h):
    D=[observations(w,Q,h)for w in colours(g)]
    assert len(D)==729
    out=[]
    for d in (1,-1,0):
        for i in range(1,h+1):
            a=0 if d<0 else (1<<(3*i))-1
            b=0 if d>0 else (1<<(3*i))-1
            n=len(set((x&a,y&b)for x,y in D))
            if n==729:break
        out.extend([n,i if n==729 else ''])
    return out

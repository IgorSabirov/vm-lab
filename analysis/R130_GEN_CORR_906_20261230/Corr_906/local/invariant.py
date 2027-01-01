"""A basis-independent (under U(1)^7) test using only complex SIX-ladder channels at leading order."""
from itertools import product
from fractions import Fraction as F
from collections import defaultdict
import csv,sys,math
import numpy as np
from pathlib import Path
out=Path(sys.argv[1])
cols=defaultdict(dict)
for r in csv.DictReader(open(out/'full.csv')):cols[r['start']][r['lower'],r['raise']]=F(r['c7'])
def vector(a,b):return tuple(int(str(k)in a)-int(str(k)in b) for k in range(1,8))
def qcode(a,b):return sum(11**i*j for i,j in enumerate(vector(a,b)))
checks={r['input']:int(r['sign_can_flip'])for r in csv.DictReader(open(out/'gauge.csv'))}
def halves(groups):
    ret={}
    for w in product(*groups):
        u=sum(c[0]for c in w)
        m=math.prod(c[1]for c in w)
        if u not in ret:ret[u]=[0,0,()]
        ret[u][0]+=1
        if abs(m)>abs(ret[u][1]):ret[u][1:]=[m,tuple(c[2]for c in w)]
    return ret
def solve(d):
    G=[[]for _ in range(7)];V=[]
    for (a,b),c in d.items():
        if not c:continue
        v=vector(a,b);j=v.index(0);x=int(192*c)
        assert x==192*c
        V.append(v)
        G[j].extend([(qcode(a,b),x,(a,b)),(-qcode(a,b),-x,(b,a))])
    # First vector's orientation fixes one representative per conjugate pair.
    G[0]=G[0][::2]
    left=halves(G[:3]);right=halves(G[3:])
    best=0;w=();count=0
    for val,(k,m,a) in left.items():
        if -val not in right:continue
        l,n,b=right[-val];count+=k*l
        if abs(m*n)>abs(best):best=m*n;w=a+b
    if w:
        assert all(sum(vector(a,b)[j]for a,b in w)==0 for j in range(7))
        return count,F(-best,192**7),w,None
    # Explicit local rephasing that flips every nonzero term.
    for mod in [2,4,6,8,12]:
        for v in product(range(mod),repeat=6):
            s=(*v,0)
            if all(sum(a*b for a,b in zip(row,s))%mod==mod//2 for row in V):
                return count,0,(),(mod,s)
    raise RuntimeError()
rows=[]
for w,d in cols.items():
    k,c,config,phase=solve(d)
    assert checks[w]==int(not k)
    print(w,k,c,phase,flush=True)
    rows.append([w,k,c,' '.join(a+'-'+b for a,b in config),'' if phase is None else phase[0],'' if phase is None else ' '.join(map(str,phase[1]))])
with open(out/'independent_phases.csv','w')as f:
    z=csv.writer(f);z.writerow('input invariant_pairs imag49 components mod angles'.split());z.writerows(rows)

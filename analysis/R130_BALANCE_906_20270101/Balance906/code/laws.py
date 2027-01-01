"""Enumerate collision rules, with a second check on isolating words."""
from itertools import permutations, combinations
from collections import Counter
import sys, json, math
from pathlib import Path
here=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(here/'inputs/Horizon/Horizon906/src'))
sys.path.insert(0,str(here/'charges'))
import rings as R
from classify import counts, parity
assertions=__debug__
if not assertions: raise RuntimeError("Enable assertions")
X=tuple(sorted(R.dr))
def a(x):return x&1
def b(x):return (x>>1)&1
def r(x):return (x>>2).bit_count()
def h(x):return (x&(x>>2)&3).bit_count()
def p(x):return x&~((x&3)<<2)
def aa(x):return int(bool(x&5))
def z(w):
    m,c,r,h=counts(w)
    return c-r
def pairtest(x,y):
    flags=(a(y)-r(y)==b(x)-r(x),h(x)==h(y),(aa(y)-aa(x)-b(x))%2==0)
    for w,d in [((3,x,0),(3,y,0)),((0,y,3),(0,x,3))]:
        f=R.Q(d)
        assert flags==(z(w)==z(f),counts(w)[3]==counts(f)[3],parity(w)==parity(f))
    return flags
tests={(x,y):pairtest(x,y) for x in X for y in X}
def cycles(f):
    ans=[]
    for x in X:
        if not any(x in cycle for cycle in ans):
            seq=[x]
            while f[seq[-1]]!=x:seq.append(f[seq[-1]])
            ans.append(tuple(seq))
    return tuple(ans)
def label(c):return ''.join('('+R.out(seq)+')' for seq in c)
def search():
    hist=Counter()
    details=[]
    for ys in permutations(X):
        f=dict(zip(X,ys))
        xi,hc,pi=map(all,zip(*(tests[k] for k in f.items())))
        compat=all(p(f[p(x)])==p(f[x]) for x in X)
        sym=all(R.mir(f[R.mir(f[x])])==x for x in X)
        c=cycles(f)
        order=math.lcm(*map(len,c))
        ok=[name for name,v in zip(('Xi','H','Pi','P','mirror','order4'),(xi,hc,pi,compat,sym,order==4)) if v]
        for k in range(len(ok)+1):
            for subset in combinations(ok,k):hist['+'.join(subset) or 'all']+=1
        if xi:details.append(dict(rule=label(c),order=order,conditions=ok,original=f==R.dr))
    return dict(counts=dict(sorted(hist.items())),preserving_Xi=details,original=label(cycles(R.dr)))
def controls():
    out={}
    for word in ('013','032','031','310','360'):
        w=R.read(word)
        seq={'start':w,'D':R.D(w,1),'Q':R.Q(w),'QD':R.Q(R.D(w,1)),'DQ':R.D(R.Q(w),1),'QDinv':R.Q(R.D(w,-1))}
        out[word]={k:[R.out(v),z(v),parity(v)] for k,v in seq.items()}
    return out
data=search()
data['control_columns']=['word','Xi','Pi']
data['controls']=controls()
print(json.dumps(data,indent=2))

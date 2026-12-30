from core import *
from math import gcd
from itertools import combinations
from functools import lru_cache
@lru_cache(maxsize=None)
def seeds(n,k):
 masks=[[sum(1<<i for i in sel)for sel in combinations(range(n),int(j))]for j in k]
 return sorted(set(rot(tuple((int((i>>j)&1)+2*((p>>j)&1),int((o>>j)&1)+2*((q>>j)&1))for j in range(n)))for i,o,p,q in product(*masks)))
def block(words,groups):
 h={}
 for w in words:
   n,p,a=profile(w)
   k=(n,tuple((i//g,p//g)for i in a for g in [gcd(i,p)]))
   h.setdefault(k,[]).append(w)
 groups.extend(v for v in h.values()if len(v)>1)
def scan(words,L,sign):
    law=dict(zip(map(decode,range(16)),parse(L)))
    if sign<0:law={b:a for a,b in law.items()}
    groups=[words]
    for t in range(1,100):
        ng=[]
        for v in groups:block(v if t==1 else (tick(w,law,sign)for w in v),ng)
        if not ng:return t
        groups=ng
    return 0
def enc(w):return ''.join(format(m(a,b),'X')for a,b in w)
def run(n,loads,goal=orbit,csvfile="sectors.csv",loud=True):
 rows=[r for r in csv.DictReader(open(csvfile)) if int(r['N'])==n and r['load'] in loads]
 assert len(rows)==9*len(loads)
 keep={r['law'] for r in rows}
 pairs=[]
 for r in rows:
  if r['law'] not in keep:continue
  if int(r['loop']):
    for s in [-1,1]:check(r['law'],n,s,r['x'],r['y'],int(r['loop']),r['load'])
    keep.remove(r['law']);pairs.append(r)
 if len(keep)!=1:print('remains',keep,loads);return
 law,=keep
 assert all((v,u)==v2 for (x,y),(u,v)in zip(map(decode,range(16)),parse(law)) for v2 in [parse(law)[m(y,x)]])
 words=set(goal(z)for k in loads for z in seeds(n,k))
 if goal==rot and any(orbit(z)!=z and orbit(z) in words for z in words):
    print('unobservable by mirror',n,loads);return
 rst=[scan(words,law,s)for s in [-1,1]]
 if loud:print(n,loads,len(words),law,rst)
 return law,len(words),*rst

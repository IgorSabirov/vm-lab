"""Crosswalk the pair histories to unique pre-I states in the closure."""
import csv,collections
from pathlib import Path
import sys
sys.path.insert(0,str(Path('synch').resolve()))
import tagged as t
from functools import lru_cache
def rows(f):
    with open(f) as stream:yield from csv.DictReader(stream)
@lru_cache(maxsize=65536)
def step(x):
    v,op,E=t.I(t.Q(x,-1),-1)
    return t.L(v,-1)
def parse(w):
    return tuple(tuple(('',(0,1,0,0,2,3)[(int(c,16)>>j)&5]) for j in (0,1)) for c in w)
def shift(w,i):return w[i:]+w[:i]
def rel(x,y):
    # For rotationally symmetric references compare modulo the stabilizer.
    return min((shift(x,i),shift(y,i)) for i in range(len(x)))
events=collections.Counter()
for r in rows('synch/witness_pair.csv'):
    x,y=parse(r['postL']),parse(r['alt'])
    for j in range(int(r['first_I'])):x,y=step(x),step(y)
    events[rel(t.show(t.Q(x,-1)),t.show(t.Q(y,-1)))]+=1
g=collections.Counter()
for r in rows('allcol/actual_paths.csv'):
    if r['minimum']=='2':
        assert r['minimum_delayed']=='2'
        g[rel(r['preI'],r['other'])]+=1
print('Histories',sum(events.values()),'normalized pairs',len(events),'cost two rows',sum(g.values()),'after quotient',len(g))
assert set(g)==set(events)
print('Rows per simultaneous rotation class',collections.Counter(g.values()))
print('Histories per simultaneous rotation class',collections.Counter(events.values()))
for mode in ('actual','both'):
    normalized=set();delayed=set()
    for r in rows('allcol/'+mode+'_paths.csv'):
        if r['minimum']=='-1':continue
        k=rel(r['preI'],r['other'])
        normalized.add(k)
        if int(r['minimum_delayed'])>0:delayed.add(k)
    print(mode,'distinct states up to joint rotations', len(normalized),'delayed',len(delayed))

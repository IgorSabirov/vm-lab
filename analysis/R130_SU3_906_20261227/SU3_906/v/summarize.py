"""Summarise the unshielded sweep, without providing target permutations."""
import csv,json
from collections import defaultdict,Counter
from pathlib import Path
P=Path(__file__).resolve().parent
results={}
with (P/'maps.csv').open() as f:
    for r in csv.DictReader(f):
        k=r['m']+','+r['dir']
        u=results.setdefault(k,dict(rows=0,steps=0,permutations={},max_distinct=0,joint=0))
        u['rows']+=1
        u['steps']+=4*int(r['count'])
        w=r['map']
        if r['bijective']=='1' and w[0]=='0':
            stat=u['permutations'].setdefault(w,dict(first=int(r['t']),count=0,clean123=0,clean0123=0,without3=0))
            for key in ('count','clean123','clean0123','without3'):stat[key]+=int(r[key])
with (P/'contexts.csv').open() as f:
    for r in csv.DictReader(f):
        u=results[r['m']+','+r['dir']]
        seen=[w.split('@')[0] for w in r['first_maps'].split()]
        u['max_distinct']=max(u['max_distinct'],len(seen))
        if sum(s[-1]!='3' and sum(int(c)!=i for i,c in enumerate(s))==2 for s in seen)>=2:u['joint']+=1
for u in results.values():
    assert u['steps']==4*65536*32
    assert len(u['permutations'])==6
print(json.dumps(results,indent=2,sort_keys=True))

"""Enumerate ALL reachable prefixes under arbitrary R outcomes before seeing MD."""
from design import *
import check as prior
from functools import lru_cache
def normal(z):
    i=next(i for i,(_,a,b) in enumerate(z)if b==0)
    return tuple(z[i:]+z[:i])
def go():
    preflight()
    pool=set();counts=[]
    for s in (1,-1):
        z={(normal(dense.parse(w)),j)for w in NEW for j in range(3)}
        for k in range(1,14):
            z={(normal(rings.tick(a,s,j,r)[0]),j)for a,j in z for r in [False,True]}
            visible={rings.name(a)for a,j in z};pool.update((s,v)for v in visible)
            counts.append([s,k,len(z),len(visible)])
    print('All reachable sign/word keys',len(pool),flush=True)
    records=[]
    for s,v in sorted(pool):
        H,sets,_=prior.forecast(v,s)
        h3=sets[2]
        records.append([s,v,len(v),'|'.join(map(str,h3)),h3[0] if len(h3)==1 else ''])
    save(ROOT/'freeze/counts.csv','sign k named visible',counts)
    save(ROOT/'freeze/predictions.csv','sign word current possible prediction',records)
    save(ROOT/'freeze/assignments.csv','word port sign k first_possible_visible',([w,j,s,1,'|'.join(sorted({rings.canon(rings.tick(tuple(dense.parse(w)),s,j,r)[0]) for r in (0,1)}))]for w,j,s in it.product(NEW,range(3),(1,-1))))
    print('Finished prior to MD',len(records),sum(r[-1]!='' for r in records),flush=True)
if __name__=='__main__':go()

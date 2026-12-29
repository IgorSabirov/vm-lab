"""Enumerate all 4^8 single-address lifts. No layer targets or polarity labels used for fitting."""
import csv,gzip,itertools as it,sys
from pathlib import Path
from collections import Counter,defaultdict
from functools import lru_cache
assert __debug__
base=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def save(stem,header,rows):
    with (out/(stem+'.csv')).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(header.split());w.writerows(rows)
def movies():
    with gzip.open(base/'data/fields.csv.gz','rt')as f:
        tab=csv.reader(f);next(tab)
        for (m,L,d),group in it.groupby(tab,key=lambda r:tuple(map(int,r[:3]))):
            seq=[]
            for r in group:
                cs=[set() for j in range(4)]
                for c in r[-1].split():
                    x,y,z=map(int,c.split('.'));cs[z].add(y*L+x)
                seq.append(tuple(map(frozenset,cs)))
            assert len(seq)==4*L+3
            yield m,L,d,seq
@lru_cache(80000)
def neighbors(L,i):
    y,x=divmod(i,L)
    return tuple((y+j)%L*L+(x+k)%L for j,k in ((0,1),(0,-1),(1,0),(-1,0),(1,1),(1,-1),(-1,1),(-1,-1)))
def step(z,L,m):
    P,X=z;z=Counter();veto=set()
    for i in X:
        b=neighbors(L,i)
        z.update(b[:4]);veto.update(b[4:])
    return X, P ^ {i for i,n in z.items() if n<=m and i not in veto}
def constraints():
    tests=defaultdict(set)
    for m,L,d,seq in movies():
        if L>32: continue
        for c in (1,2,3):
            for a,b,e,g in zip(seq,seq[1:],seq[2:],seq[3:]):
                A,B,C,D=a[c],b[c],e[c],g[c]
                v={p:8*(p in A)+4*(p in B)+2*(p in C)+(p in D) for p in A|B|C|D}
                for flip in (0,1):
                    if flip:v={i:int(f'{s:04b}'[::-1],2)for i,s in v.items()}
                    sites=set(v)
                    for i in v:sites.update(neighbors(L,i))
                    if len(sites)<L*L:tests[c].add((m,0,(0,)*4,(0,)*4))
                    for i in sites:
                        b0=neighbors(L,i)
                        ns=[v.get(p,0)>>1 for p in b0]
                        tests[c].add((m,v.get(i,0),tuple(sorted(ns[:4])),tuple(sorted(ns[4:]))))
    return tests
def discover():
    tab=constraints();report=[];fits=[]
    for c in sorted(tab):
        obs=sorted({r[1] for r in tab[c]})
        supp=sorted({x for s in obs for x in (s>>1,s&7)})
        cases=sorted(tab[c])
        for sign,k in it.product((1,-1),(1,2,3)):
            free=4**(8-len(supp));projected=overlap=success=0
            domain=[(k,)if i&2 else tuple(j for j in range(4)if j!=k) for i in supp]
            for vals in it.product(*domain):
                projected+=free
                D=[0]*8
                for i,v in zip(supp,vals):D[i]=v
                P=[v&1 for v in D];X=[v>>1 for v in D]
                if sign<0:P,X=X,P
                if any(X[s>>1]!=P[s&7] for s in obs):continue
                overlap+=free
                def ok(m,s,a,b):
                    f=not any(X[h]for h in b) and 1<=sum(X[h]for h in a)<=m
                    return X[s&7]==(P[s>>1]^f)
                if all(ok(*row) for row in cases):
                    success+=free
                    fits.append([c,k,sign,''.join(str(D[i]) if i in supp else '-' for i in range(8)),free])
            report.append([c,k,sign,len(supp),len(cases),65536,projected,overlap,success,success//free])
    save('search','input_color proposed_output_color sign observed_patterns local_tests raw_tables project_compatible overlap_compatible valid_tables distinct_on_support',report)
    save('lifts','input_color proposed_output_color sign word_000_to_111 completions',fits)
    print('lifts',fits,flush=True)
    return fits
if __name__=='__main__':discover()

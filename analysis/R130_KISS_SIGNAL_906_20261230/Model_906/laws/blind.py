#!/usr/bin/env python3
"""No known colours, only the initial occupancy pattern and both length records."""
from lcheck import *
from functools import lru_cache
NZ=(3,6,7,9,11,12,13,14,15)
def hx(x):return ''.join('%X'%v for v in x)
@lru_cache(None)
def blocks(inv_pair):
    # The inverse free letter is never queried on a full entry.
    tab=((),inv_pair)
    good=[]
    for x,a,y in product(NZ,repeat=3):
        u=(0,x,a,y)
        # At positive step 1, each split is a strict size increase.
        if any(i in (3,12) for i in u):continue
        # Across adjacent blocks the seam must be exactly 1|2 after Q^-1 L^-1.
        if (inv_pair[x]&10)!=2 or (inv_pair[y]&5)!=1:continue
        # No internal split on the same inverse half-step.
        if len(advance(list(u),tab,-1))==3:good.append(u)
    return tuple(good)
def compatible_starts(law):
    v=table(law)[1]
    return blocks(tuple(v[j] if j in NZ else 0 for j in range(16)))
SEEDS=[''.join(v) for v in product(Z,repeat=2)]
OBS={s:read(word(s)) for s in SEEDS}
TYPES={}
for s in SEEDS:
    ref=next((u for u in TYPES if OBS[u]==OBS[s]),None)
    if ref is None: TYPES[s]=[s]
    else: TYPES[ref].append(s)
ALT={s:[] for s in TYPES}
assert all([x[:3] for x in obs]==[x[:3] for x in OBS['69']] for obs in OBS.values())
def analyze(key,actual):
    obs=read(word(actual));rows=[];states_out=[]
    n=len(actual)
    for law in LAWS:
        tab=table(law)
        bs=compatible_starts(law)
        counts=[len(NZ)**(3*n)]+[0]*LIMIT
        for i,a in enumerate(bs):
            for b in ([()] if n==1 else bs[i:]):
                start=list(a+b)
                weight=1 if not b or a==b else 2
                dp=depth(start,tab,1,obs[0])
                dm=1 if dp==1 else depth(start,tab,-1,obs[1][:dp+1])
                score=min(dp,dm)
                assert score>=1
                if n==2 and score>=2:
                    for u in TYPES:
                        target=OBS[u]
                        da=depth(start,tab,1,target[0])
                        db=depth(start,tab,-1,target[1])
                        ALT[u].append((txt(law),min(da,db),weight,hx(start)))
                for k in range(1,score+1):counts[k]+=weight
                if score==LIMIT:
                    states_out.append(dict(sample=key,law=txt(law),representative=hx(start),rotations=weight))
        assert counts[1]==len(bs)**n
        rows.append(dict(sample=key,law=txt(law),symmetric=int(sym(law)),**{f'r{k}':v for k,v in enumerate(counts)}))
    return rows,states_out
def main():
    if not __debug__:raise RuntimeError('Run without -O')
    allrows=[]; group_counts=[]; exact=[]
    for key,actual in (('one','F'),('two','69')):
        rows,states_out=analyze(key,actual)
        allrows.extend(rows);exact.extend(states_out)
        for r in range(LIMIT+1):
            col=f'r{r}'
            m=[v for v in rows if v[col]]
            group_counts.append(dict(sample=key,radius=r,laws=len(m),symmetric=sum(v['symmetric'] for v in m),
                starts_and_laws=sum(v[col] for v in m),starts_given_true=next(v[col] for v in m if v['law']==txt(TRUE))))
        print(key,[v['laws'] for v in group_counts[-8:]])
    assert [v['laws'] for v in group_counts if v['sample']=='two']==[1296,1296,400,96,3,1,1,1]
    assert [v['representative'] for v in exact if v['sample']=='two']==['09660996']
    assert [v['laws'] for v in group_counts if v['sample']=='one']==[1296,1296,400,149,32,32,32,32]
    periods=Counter()
    for item in exact:
        l=tuple(tuple(map(int,a)) for a in item['law'].split('.'))
        x=x0=list(int(c,16) for c in item['representative'])
        item['period']=''
        if item['sample']=='one':
            for t in range(1,7):
                x=advance(x,table(l),1)
                if H.cyclic(tuple(x))==H.cyclic(tuple(x0)):
                    item['period']=t
                    periods[t]+=1
                    break
            assert item['period'] in (3,6)
    assert periods=={3:72,6:8}
    write('blind_depths.csv',allrows);write('blind_counts.csv',group_counts);write('blind_final.csv',exact)
    # Forecasts after conditioning on r=5. Future data are excluded from selection.
    winning=[r['law'] for r in allrows if r['sample']=='two' and r['r5']]
    assert len(winning)==1
    t=tuple(tuple(map(int,l)) for l in winning[0].split('.'))
    obs=read(word('69'))
    possible=[]
    for a,b in product(compatible_starts(t),repeat=2):
        x=list(a+b)
        if all(depth(x,table(t),s,obs[i][:6])==5 for i,s in enumerate((1,-1))):
            possible.append(hx(x))
    assert len(possible)==2 and len(set(H.cyclic(w) for w in possible))==1
    test=[]; sample=min(possible)
    for s in (1,-1):
        x=list(map(lambda v:int(v,16),sample))
        for j,real in enumerate(states(word('69'),s,48)):
            assert H.cyclic(hx(x))==H.cyclic(tostr(real))
            test.append(dict(time=s*j,fit=int(j<=5),forecast=hx(x),observed=tostr(real),
                             predicted_length=len(x),actual_length=len(real)))
            x=advance(x,table(t),s)
    write('forecast.csv',test)
    assert len(TYPES)==4
    diag=[]; detail=[]
    for u,v in TYPES.items():
        for k in range(2,LIMIT+1):
            valid=[(l,wt,x) for l,j,wt,x in ALT[u] if j>=k]
            laws=set(l for l,wt,x in valid)
            diag.append(dict(representative=u,all_z=' '.join(v),n_known=len(v),radius=k,
                      laws=len(laws),states_and_laws=sum(q[1] for q in valid),
                      true_states=sum(q[1] for q in valid if q[0]==txt(TRUE))))
            if k==LIMIT:
                for l,wt,x in valid:
                    detail.append(dict(representative=u,law=l,rotations=wt,start=x))
    write('all_pairs.csv',diag);write('pair_final.csv',detail)
    assert [next(d['radius'] for d in diag if d['representative']==i and d['laws']==1)
            for i in ('6B','69','6D')]==[4,5,6]
    for r in detail:
        if r['representative']=='66':continue
        assert r['law']==txt(TRUE)
    # Group the remaining microscopic alternatives by longer length records.
    later=[]
    def mirror(v):
        vals=[int(c,16) for c in v]
        return hx([((m&5)<<1)|((m&10)>>1) for m in reversed(vals)])
    def orbit(v):
        return min(H.cyclic(v),H.cyclic(mirror(v)))
    for i in ('6B','6D','69'):
        seen={}; audit={}
        for z in TYPES[i]:
            start=word(z)
            seen[z]=orbit(start)
            audit[z]=[[len(v) for v in states(start,s,24)] for s in (1,-1)]
        first=None
        for k in range(7,25):
            groups={}
            for z,v in audit.items():
                groups.setdefault(tuple(u for seq in v for u in seq[:k+1]),[]).append(z)
            for bucket in groups.values():
                later.append(dict(reference=i,radius=k,starts=' '.join(bucket),
                    n_starts=len(bucket),n_up_to_dihedral=len({seen[z] for z in bucket})))
            if first is None and all(len({seen[z] for z in b})==1 for b in groups.values()):first=k
        assert first=={'6B':18,'6D':9,'69':7}[i]
    write('later.csv',later)
    # Extra diagnostic with fully visible labelled micro-transitions.
    coverage=[]
    for start in (word('F'),word('69')):
        seen=set()
        for j,(x,y) in enumerate(zip(states(start,1,6),states(start,-1,6)),1):
            for z in (D.Q(D.I(x),1),D.L(y,-1)):
                seen.update(m for m,a,b in z)
            from math import factorial,prod
            rem=[sum(i not in seen for i in group) for group in ((1,4,5),(2,8,10),NZ)]
            coverage.append(dict(start=start,radius=j,unread=hx(sorted(set(range(16))-seen)),
                unrestricted_local_tables=prod(map(factorial,rem))))
    write('full.csv',coverage)
if __name__=='__main__':main()

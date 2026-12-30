"""Finite witnesses and exact criterion for a two-sample one-bit detector. No dependencies."""
import sys,math,csv,itertools
from pathlib import Path
from collections import Counter
from functools import lru_cache
if not __debug__: raise RuntimeError('run with assertions enabled')
out=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
out.mkdir(exist_ok=True,parents=True)
from pairlib import *
src=Path(sys.argv[2]) if len(sys.argv)>2 else Path('wide.csv')
if src.exists():
    with src.open() as f:
        orig=sorted(tuple(r[k] for k in ['solo_A','solo_B','contact_A','contact_B']) for r in csv.DictReader(f))
    assert orig==rules
def controls(r,i,d,g):
    for u,v in itertools.product((3,2,1),repeat=2):
        result=[]
        for c in (1,2,3):
            z=make(i,d,g,c,u,v)
            ini=sym(z); start=sym(z if d>0 else mix(shift(z,1),r,1))
            ev=[]
            for j in range(g+1):
                z,e=walk(z,r,d)
                if e:ev.append((j,e[1-i][0],e[i][1]))
            if len(ev)!=2 or ev[0]!=(0,2,c) or ev[1][:2]!=(g,3):break
            result.append((ini,start,ev[-1][2]))
        if len(result)==3:
            assert all(fg(r[i],r[i+2],g,c,d)==A[2] for c,A in enumerate(result,1))
            return u,v,result
    raise AssertionError((r,i,d,g))
wrows=[]
for r,i,d,g in itertools.product(rules,(0,1),(1,-1),(1,2,3)):
    u,v,result=controls(r,i,d,g)
    wrows.append((*r,'AB'[i],d,g,u,v,*[q for row in result for q in row]))
tab(out,'real','sA sB tA tB port sign gap partner0 partner1 I1 start1 out1 I2 start2 out2 I3 start3 out3',wrows)
def monitored(s,t,k):
    bad=[g for g in (1,2,3) if fg(s,t,g,k,1)==k]
    for d in (1,-1):
        for g in range(1,7):
            views=Counter((int(c!=k),int(fg(s,t,g,c,d)!=k)) for c in (1,2,3))
            assert (len(views)==3)==(fg(s,t,g,k,1)!=k)
            assert sorted(views.values()) in ([1,1,1],[1,2])
    return min(bad,default=0),app(s,k)!=k
def eqcoat(s,t): return all(app(p,c)%2==c//2 for p in (s,t) for c in range(1,4))
def extent(r):
    u=tuple(app(p,2) for p in r[2:]);v=tuple(inv(p,1) for p in r[:2])
    return (0 if u==(2,2) else 2 if u==(1,1) else 1,0 if v==(1,1) else 2 if v==(2,2) else 1)
rows=[];summary=[]
for k in (1,2,3):
    stats=Counter()
    for r in rules:
        a,b=extent(r)
        ((fA,freeA),(fB,freeB))=[monitored(r[i],r[i+2],k) for i in (0,1)]
        cache=all(eqcoat(r[i],r[i+2]) for i in (0,1))
        linked=all(r[i]!=r[i+2] for i in (0,1))
        e=not fA and not fB
        free=freeA and freeB
        nohold=a*b>0
        tests=[cache,linked,cache and linked,nohold,a==1 and b>0,a==1 and b==1,e,e and nohold,e and a==1 and b>0,e and a==1 and b==1,e and a==1 and b==2,e and free,e and free and nohold,cache and e,cache and linked and e]
        for j,z in enumerate(tests):stats[j]+=int(z)
        rows.append((*r,k,a,b,int(cache),int(linked),fA,fB,int(freeA),int(freeB),int(e),int(e and free),int(e and free and nohold)))
    summary.append([k]+[stats[j] for j in range(len(tests))])
tab(out,'classify','sA sB tA tB singleton rho_plus rho_minus shift both_active first_bad_A first_bad_B free_A free_B E E_free E_free_nohold',rows)
tab(out,'summary','singleton shift both_active shift_active pass12 P_plus_pass P_both E E_pass E_P_plus_pass E_P_both E_P_2P E_free E_free_pass shift_E shift_active_E',summary)
print('controls',len(wrows),len(wrows)*3)
for row in summary:print(row)
assert [x[:5] for x in rows if x[-1]]==[('213','213','231','231',1)]
assert len([x for x in rows if x[-2]])==2
assert len([x for x in rows if x[4]==1 and x[-3] and x[5] and x[6]])==5
for r,i,d in itertools.product(rules,(0,1),(1,-1)):
    for c in (1,2,3):
        z=[[(),()] for _ in range(7)]
        z[0][i]=(1,c); z[3][1-i]=(2,3)
        y,e=walk(list(map(tuple,z)),r,d)
        assert not e and next(a[i][1] for a in y if a[i])==(app if d==1 else inv)(r[i],c)
        assert not walk(y,r,d)[1]
for r,d in itertools.product(rules,(1,-1)):
    rho=extent(r)[0 if d==1 else 1]
    c=2 if d==1 else 1
    n=2 if rho else 3
    z=[((1,c),(2,c))]+[((),())]*(n-1)
    for i in range(n):z,_=walk(z,r,d)
    assert len(z)-n==(rho or 3)
print('free slopes and two-split witnesses passed')
assert {x[:4] for x in rows if x[7] and x[-3]}=={('213','213','231','231')}
flexible=[]
for r in rules:
    ok=[{k for k in (1,2,3) if monitored(r[i],r[i+2],k)==(0,True)} for i in (0,1)]
    if all(ok) and all(extent(r)):flexible.append(r)
assert len(flexible)==3

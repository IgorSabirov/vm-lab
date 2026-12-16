"""Count labelled rings with balanced histories. No state or time evolution."""
from math import comb,gcd
from functools import lru_cache
import sys,csv
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter,defaultdict
out=Path(sys.argv[1])
def write(name,header,rows):
    with (out/(name+'.csv')).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(header.split());w.writerows(rows)
@lru_cache(None)
def H(j,r):
    if not j:return int(r==0)
    if not r:return 1
    return sum(comb(j,i)**2*H(i,r-i) for i in range(min(j,r)+1))
def shapes(n):
    m=n//2
    for q in range(1,m//2+1):
        for j in range(m-2*q+1):
            for r in range((m-j-2*q)//2+1):
                b=m-j-2*q-2*r
                h=H(j,r)
                if h:
                    K=comb(q+j-1,j)**2*comb(b+2*q-1,2*q-1)*h
                    assert n*K%q==0
                    yield q,j,r,b,h,n*K//q
@lru_cache(None)
def comps(n,k):
    if k==0:return ((),) if n==0 else ()
    if k==1:return ((n,),)
    return tuple((i,)+z for i in range(n+1) for z in comps(n-i,k-1))
@lru_cache(None)
def blocks(q,j,r):
    groups=defaultdict(Counter)
    for t in comps(r,j):
        key=tuple(sorted(t))
        for counts in comps(j,q):
            p=0;V=[]
            for l in counts:
                V.append(l+2*sum(t[p:p+l]));p+=l
            groups[key][tuple(V)]+=1
    return groups
def endpoint(n,q,j,r,b):
    # Cyclic order starts at a marked - to + boundary of eventual domains.
    allmark=reflect=cyclic=0;K=2*q
    V=Counter()
    for group in blocks(q,j,r).values():
        for u,cu in group.items():
            for v,cv in group.items():
                V[tuple(x for t in zip(u,v) for x in t)]+=cu*cv
    sides=Counter()
    for ex in comps(b,K):
        sides[tuple(2+ex[i-1]+ex[i] for i in range(K))]+=1
    for sidesum,count in sides.items():
        for zs,mult in V.items():
            L=tuple(a+c for a,c in zip(sidesum,zs))
            assert sum(L)==n
            wt=count*mult;allmark+=wt
            if L==L[::-1]:reflect+=wt;cyclic+=wt
            elif any(L[i:]+L[:i]==L[::-1] for i in range(2,K,2)):cyclic+=wt
    assert n*cyclic%q==0 and n*allmark%q==0
    return n*allmark//q,2*reflect,n*cyclic//q
def phi(n):
    return sum(gcd(i,n)==1 for i in range(1,n+1))
def burn(X,n):
    a=sum(phi(n//d)*X[d] for d in range(1,n+1) if n%d==0)
    assert a%n==0
    return a//n
A={};G={};prin={};rows=[];piv=[];detail=[]
for n in range(1,101):
    if n%2:
        A[n]=0;G[n]=0;prin[n]=0
        continue
    m=n//2
    A[n]=2;Hend=2;G[n]=2
    for q,j,r,b,h,add in shapes(n):
        A[n]+=add
        if n<=26:
            tot,aa,gg=endpoint(n,q,j,r,b)
            assert tot==add
            Hend+=aa;G[n]+=gg
            detail.append([n,q,j,r,b,h,add,aa,gg])
    S=2**m;P=(A[n]-S)//2
    prin[n]=S-sum(prin[d] for d in range(1,n) if not n%d)
    V=sum(d*prin[d] for d in range(1,n+1) if not n%d)//2
    R=burn(A,n);Z=(R-S//2)//2
    assert 2*Z+S//2==R
    fixed=sum(n*comb(m-q-1,q-1)**2//q for q in range(1,m//2+1))
    tau=max(0,n//4-1)
    rows.append([n,A[n],S,P,V,R,S//2,Z,fixed,tau])
    if n<=26:
        M=(Hend-S)//2;D=(A[n]-Hend)//2
        Zper=(R-burn(G,n))//2
        assert M+D==P and 0<=Zper<=Z
        piv.append([n,A[n],S,P,M,D,V,G[n],Hend,2,fixed,R,S//2,Z,Zper,tau])
        print(n,A[n],S,P,M,D,R,Z,Zper,flush=True)
print('n=100',rows[-1])
head='n A S P M D V G H alternating fixed_limits R self_R pairs_R persistent_R max_finite_tau'
write('counts100','n A S P V R self_R pairs_R fixed_limits max_finite_tau',rows)
write('limits26',head,piv)
write('contributions26','n q j r b Hjr labelled self_at_limit self_mod_rotation_at_limit',detail)

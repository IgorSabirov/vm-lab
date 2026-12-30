"""Independent Q7 short-time certificate, integer 14H and unnormalised Fock kets."""
import json,sys,csv,itertools as it,math
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from sympy import Matrix,diag,zeros,eye,I,conjugate,simplify,Rational as Q,sqrt
out=Path(sys.argv[1])
rim=tuple(map(tuple,json.load(open('inputs/Q7_Tick/base/original/rewiring_positions.json'))[0]['first_ring']))
def shift(a,b,s=1):return tuple(x+s*y for x,y in zip(a,b))
def sq(u):return sum(x*x for x in u)
delta=[p for p in it.product([-1,0,1],repeat=3) if sq(p)==2]
@lru_cache(None)
def moves(ring,j):
    a,b=ring[j-1],ring[(j+1)%7]
    if sq(shift(a,b,-1))!=2:return []
    v=[]
    for u in delta:
        c=shift(a,u)
        if c in ring or sq(shift(b,c,-1))!=2:continue
        s=ring[:j]+(c,)+ring[j+1:]
        v.append(tuple(shift(x,s[0],-1) for x in s))
    return v
@lru_cache(None)
def force(w,r):
    return tuple(sum((7*((w>>j)&1)-3)*r[j][mu] for j in range(7)) for mu in range(3))
def label(w):return ''.join(str(j+1)for j in range(7)if w&(1<<j))
allw=[w for w in range(128)if w.bit_count()==3]
dark=[w for w in allw if sq(force(w,rim))==0];L=len(dark)
assert L==5
labels=list(map(label,dark))
def apply(x):
    y=defaultdict(int)
    for (w,r,n),a in x.items():
        if sum(n):y[w,r,n]+=a*14*sum(n)
        for j in range(7):
            k=(j+1)%7
            if ((w>>j)^(w>>k))&1:y[w^(1<<j)^(1<<k),r,n]+=14*a
            if w&(1<<j):
                for rr in moves(r,j):y[w,rr,n]+=7*a
        for j,v in enumerate(force(w,r)):
            if v:
                y[w,r,n[:j]+(n[j]+1,)+n[j+1:]]+=a*v
                if n[j]:y[w,r,n[:j]+(n[j]-1,)+n[j+1:]]+=a*v*n[j]
    return y
def series(w,d):
    p=[{(w,rim,(0,0,0)):1}]
    for j in range(d):p.append(apply(p[-1]))
    return p
def gram(a,b):
    # Matrix element of N. Weight n! for each unnormalised monomial.
    return sum(x*b.get(key,0)*sum(key[2])*math.prod(map(math.factorial,key[2])) for key,x in a.items() if sum(key[2]))
def coeff(col,k):
    ans=zeros(len(col))
    for a in range(2,k-1):
        b=k-a
        T=Matrix([[gram(i[a],j[b])for j in col] for i in col])
        ans+=T*(I**a)*((-I)**b)*Q(1,14**k*math.factorial(a)*math.factorial(b))
    assert ans==ans.H
    return ans
def dump(matrix):return [[str(v) for v in r]for r in matrix.tolist()]
cols=[series(w,4) for w in dark]
assert all(gram(c[1],c[1])==0 for c in cols)
M=coeff(cols,4);T=coeff(cols,5);U=coeff(cols,6)
ints=M*196
assert all(a.is_Integer for a in ints)
minors=[ints[:j,:j].det()for j in range(1,L+1)]
assert all(z>0 for z in minors)
occupancy=Matrix([[(w>>j)&1 for w in dark]for j in range(7)])
weights=Matrix([1,1,2,1,2])/7
assert occupancy*weights==Matrix([Q(3,7)]*7) and occupancy.rank()==5
D=sum(M[j,j]*weights[j] for j in range(L))
u=Matrix([1,1,0,0,1]);v=Matrix([0,1,1,1,0])
# The two triangles are (125,136,357), (136,246,147).
assert M==diag(*M.diagonal())+(u*u.T+v*v.T-diag(*(u+v)))/4
low=Matrix([I,1,-1-I,I,-1-I])/sqrt(7)
high=Matrix([1,1,sqrt(2),1,sqrt(2)])/sqrt(7)
def evals(z):
    assert simplify((z.H*z)[0])==1
    return [str(simplify((z.H*K*z)[0]))for K in [M,T,U]]
assert D==Q(1003,1372)
assert simplify((low.H*M*low)[0])==D-Q(2,7)
assert simplify((high.H*M*high)[0]-D-(1+2*sqrt(2))/7)==0
rows=[]
for w in allw:
    c=series(w,1)
    k2=Q(gram(c[1],c[1]),14**2)
    assert k2==Q(sq(force(w,rim)),196)
    rows.append([label(w),w,*force(w,rim),str(k2)])
with open(out/'forces.csv','w')as fp:
    t=csv.writer(fp);t.writerow(['word','mask','14Fx','14Fy','14Fz','N2']);t.writerows(rows)
zz=Matrix([1,1,sqrt(2)*I,1,sqrt(2)])/sqrt(7)
report=dict(basis=labels,order4=dump(M),order5=dump(T),order6=dump(U),matrix196=dump(ints),leading_minors196=list(map(int,minors)),polynomial196=str(ints.charpoly().as_expr().factor()),
    equal_marginals=list(map(str,weights)),unbiased=str(D),extrema=dict(low=evals(low),high=evals(high)),conjugate=[evals(zz),evals(zz.conjugate())],uniform35_variance=str(sum(Q(r[-1])for r in rows)/35))
print('basis',labels,'M*196',ints,'minors',minors,'T',T,'phase',report['conjugate'],'bounds',report['extrema'],'uniform35',report['uniform35_variance'],flush=True)
json.dump(report,open(out/'certificate.json','w'),indent=2)

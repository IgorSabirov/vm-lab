"""Exact enumeration of individual R021 paths. No precomputed adjacency or dynamics."""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
from math import factorial as fac, comb
from pathlib import Path
import csv, sys, json
import sympy as sp
out=Path(sys.argv[1])
r0=tuple(map(tuple,json.load(open('inputs/rewiring_positions.json'))[0]['first_ring']))
def square(a,b):return sum((x-y)**2 for x,y in zip(a,b))
def shift(a,b):return tuple(x+y for x,y in zip(a,b))
def points(a):
    return {shift(a,d) for d in product((-1,0,1),repeat=3) if sum(x*x for x in d)==2}
def words(w):return ''.join(map(str,sorted(i+1 for i in w)))
def force(w,r):
    return tuple(7*sum(v[i] for i in w)-3*sum(v) for v in zip(*r))
states=[frozenset(x) for x in combinations(range(7),3)]
dark=sorted([w for w in states if not any(force(w,r0))],key=lambda w:sum(2**i for i in w))
Z=[words(w) for w in dark]
assert len(Z)==5
vac=(0,0,0)
# Coefficients for 14H in the orthogonal unnormalized creation basis.
@cache
def act(x):
    w,r,f=x; result=[]
    for i in sorted(w):
        for k in [(i-1)%7,(i+1)%7]:
            if k not in w:
                result.append(((w^{i,k},r,f),'T',14))
        a,b=r[(i-1)%7],r[(i+1)%7]
        if square(a,b)==2:
            for p in sorted((points(a)&points(b))-set(r)):
                rr=r[:i]+(p,)+r[i+1:]
                offset=tuple(-a for a in rr[0])
                rr=tuple(shift(pt,offset) for pt in rr)
                result.append(((w,rr,f),'G',7))
    if sum(f):result.append((x,'N',14*sum(f)))
    for i,c in enumerate(force(w,r)):
        if not c:continue
        for inc,symbol in [(1,'+'),(-1,'-')]:
            if f[i]+inc<0:continue
            g=f[:i]+(f[i]+inc,)+f[i+1:]
            result.append(((w,r,g),symbol,c if inc==1 else c*f[i]))
    return tuple(result)
def wt(x):
    a,b,c=x[-1];return fac(a)*fac(b)*fac(c)
def write(file,names,rows):
    with (out/(file+'.csv')).open('w') as f:
        t=csv.writer(f,lineterminator='\n')
        t.writerow(names.split());t.writerows(rows)
start={(w,r0,vac):[(i,'',(0,),1)] for i,w in enumerate(dark)}
layers=[start]
def advance(a):
    b=defaultdict(list)
    for x,ps in a.items():
        for y,verb,v in act(x):
            b[y].extend((i,s+verb,spec+(sum(y[-1]),),c*v) for i,s,spec,c in ps)
    return b
for k in range(3):layers.append(advance(layers[-1]))
# One matrix insertion at every possible cut of each complete path.
groups=defaultdict(lambda: [0,0,0])
detail=defaultdict(lambda: [0,0])
init=defaultdict(lambda: [0,0,0])
first={}
def runs(k):
    d=k//2; lay=layers[d]
    for x,p1 in lay.items():
        center=act(x) if k%2 else [(x,'',1)]
        for y,step,amp in center:
            if y not in lay:continue
            for j,a,n,m in p1:
                for i,b,r,t in lay[y]:
                    if i>j:continue
                    s=a+step+b[::-1].translate(str.maketrans('+-','-+'))
                    curve=n+r[(None if k%2 else -2)::-1]
                    assert len(s)==k and len(curve)==k+1
                    temporal=sum(((-1)**h)*comb(k,h)*v for h,v in enumerate(curve))
                    word=tuple(s.count(l) for l in 'TGN')+(s.count('+')+s.count('-'),)
                    q=groups[k,i,j,word];q[0]+=1
                    n0=init[k,i,j];n0[0]+=1
                    if any(curve):n0[1]+=1
                    if not temporal:continue
                    n0[2]+=1
                    value=(-1)**d * temporal * m*amp*t*wt(y)
                    q[1]+=1;q[2]+=value
                    f=detail[k,i,j,s]
                    f[0]+=1;f[1]+=value
for k in range(4,8):runs(k)
def scale(v,k):return F(v,fac(k)*14**k)
def vals(k,i,j):
    return {w:scale(x[-1],k) for (p,a,b,w),x in groups.items() if (p,a,b)==(k,i,j)}
def total(k,i,j,enabled='TGNV'):
    if j<i:return (-1)**k*total(k,j,i,enabled)
    return sum((v for w,v in vals(k,i,j).items() if all(not n or s in enabled for n,s in zip(w,'TGNV'))),F(0))
write('counts','k row col paths reachable_excitation nonzero_temporal_weight value',[
    (k,Z[i],Z[j],*init[k,i,j],total(k,i,j)) for k in range(4,8) for i in range(5) for j in range(i,5)])
write('monomials','k row col T G N V count nonzero_temporal amplitude',[
    (k,Z[i],Z[j],*w,a,b,scale(c,k)) for (k,i,j,w),(a,b,c) in sorted(groups.items()) if b])
write('sequences','k row col chronological total amplitude',[
    (k,Z[i],Z[j],s,a,scale(b,k)) for (k,i,j,s),(a,b) in sorted(detail.items())])
# The following comparisons read the earlier numbers only after summation.
old=json.load(open('inputs/certificate.json'));odd=json.load(open('inputs/odd.json'))
assert old['basis']==Z
for k in range(4,8):
    table=(old if k<7 else odd)['order'+str(k)]
    for i in range(5):
        for j in range(5):
            assert total(k,i,j)*sp.I**(k%2)==sp.sympify(table[i][j]),(i,j,k,total(k,i,j),table[i][j])
def abValue(v,a,b):
    # Imaginary antisymmetric matrix i*v on the full ordered basis.
    I=sp.I
    z=sp.Matrix([a*I,1,-1-I*b,I*b,-1-I*a])
    return sp.simplify((z.H*(I*sp.Matrix(v))*z)[0]/7)
powers=list(sorted(set(w for (k,i,j,w),x in groups.items() if k==7 and x[2])))
print('Z',Z,'powers',powers)
parts=[]
for w in powers:
    A=[[(-1 if i>j else 1)*vals(7,min(i,j),max(i,j)).get(w,F(0)) for j in range(5)] for i in range(5)]
    parts.append((*w,*[abValue(A,a,b) for a,b in product([1,-1],repeat=2)],*[A[i][j] for i,j in combinations(range(5),2)]))
write('W7_parts','T G N V pp pm mp mm '+' '.join(Z[i]+'_'+Z[j] for i,j in combinations(range(5),2)),parts)
absums=[]
for enabled in ['TGNV','TNV','GNV','TGN','TGV','TV']:
    A=[[total(7,i,j,enabled) for j in range(5)] for i in range(5)]
    absums.append((enabled,sp.Matrix(A).rank(),*[abValue(A,a,b) for a,b in product([1,-1],repeat=2)],*[A[i][j] for i,j in combinations(range(5),2)]))
write('ablations','enabled rank pp pm mp mm '+' '.join(Z[i]+'_'+Z[j] for i,j in combinations(range(5),2)),absums)
support=[]
for i,j in combinations(range(5),2):
    x,y=dark[i],dark[j]
    names=[k for k,w in enumerate(dark) if w&(x^y)==(y-x) and w^(x^y) in dark]
    assert names==[j]
    support.append((Z[i],Z[j],len(x^y),words(x^y),words(x-y),words(y-x),total(7,i,j)))
write('support','row col Hamming sites create destroy W7_over_i',support)
for k,i,j,w in groups:
    if k==5:assert groups[k,i,j,w][-1]==0
print('All 100 entries matched, t^5 vanishes by monomial.')

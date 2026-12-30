"""Lower rank certificates for Geo_906 at g=1/2.
Only standard Python + NumPy/SciPy (the latter only suggest the row subset and inverse).
Run with the local law.py and second.py.
"""
import sys
from fractions import Fraction as Fr
from math import factorial, isqrt
from functools import lru_cache
from itertools import product
from collections import defaultdict
import numpy as np
from scipy.linalg import qr
import second as m
import law
Q=2**70
r=m.r=law.Ring('906')
names0=tuple(i for i,_ in r.start)
names1=tuple(r.join(r.half(i,1),r.half((i+1)%3,0))for i in names0)
namesC=(r.join(r.half(r.half(1,0),1),r.half(r.half(1,1),0)),r.join(r.half(r.half(1,1),1),2),r.join(0,r.half(r.half(1,0),0)))
W=('C21','7B0','B60','970','B70','960')
basis=[tuple((u,int(a,16))for u,a in zip(namesC if w=='C21' else names1,w))for w in W]
# Deterministic approximations; each real or imaginary coefficient error < 1/Q.
# x approximates an angle by flooring to multiples of 2^-100. Taylor to degree 64.
assert Fr(2**65,factorial(65))+Fr(1,2**100)<Fr(1,2*Q)
@lru_cache(None)
def trig(rad2):
 assert 0<=rad2<=4
 x=Fr(isqrt(int(rad2*2**200)),2**100)
 return tuple(round(Q*sum((-1)**(i//2)*x**i/factorial(i)for i in range(b,65,2)))for b in (0,1))
def gate(x,op,s):
 if op=='N':
  n=5-m.R(x);assert 0<=n<=2
  c,b=trig(n*n)
  yield x,(c,-s*b)
 elif op=='J':
  y=m.I(x)
  if abs(len(x)-len(y))!=1 or m.R(y)>5:yield x,(Q,0);return
  c,b=trig(Fr(5-min(m.R(x),m.R(y)),4))
  yield x,(c,0);yield y,(0,-s*b)
 elif op=='P':
  idx=m.toggles(x)
  assert len(idx)<=2
  for flags in product((1,-1),repeat=len(idx)):
   y=x;t=(4//2**len(idx),0)
   for j,b in zip(idx,flags):
    if b==-1:y=m.toggle(y,j)
    t=law.mul(t,(1,s*b))
   yield y,t
 else:
  for y,z in m.terms(x,op,s,None):
   assert z==1
   yield y,(1,0)
def step(v,s):
 for op in ('NJIQPS' if s==1 else 'SPQIJN'):
  nxt={}
  for x,row in v.items():
   for y,b in gate(x,op,s):
    if y not in nxt:nxt[y]=[(0,0)]*6
    nxt[y]=[law.add(a,law.mul(c,b))for a,c in zip(nxt[y],row)]
  v=nxt
 return v
# Inputs are the six named basis states in the order W above.
start={x:[(int(i==j),0)for j in range(6)] for i,x in enumerate(basis)}
def coeff(a):
 d=[law.norm(z)for z in a]
 for i in range(6):
  for j in range(i):
   d.extend(law.mul(law.conj(a[i]),a[j]))
 return d
def F(x):
 return sum((i>>2).bit_count()*(j&3).bit_count() for (_,i),(_,j) in zip(x,x[1:]+x[:1]))
H=2**42
def R(x):
 return sum((j>>2).bit_count()*(i&3).bit_count() for (_,i),(_,j) in zip(x,x[1:]+x[:1]))
# Confirm that the codes refer to the correct names from the original orbit.
v={r.start:[(int(j==0),0) for j in range(6)]}
for ii in range(3): v=step(v,-1)
assert set(v)==set(basis)
assert all(v[x][0]!=(0,0) for x in basis) and v[basis[2]][0]==v[basis[3]][0]
# Each column is propagated with exact integer arithmetic for one step, then
# rounded back to a grid Q^-1. This adds error <= sqrt(2*D)/Q in 2-norm for
# support size D. Max over orientations and columns is tracked conservatively.
T=17
tangent=(1+Fr(2,Q))**2
error=Fr(0)
effects={}
for s in (1,-1):
 v={x:[(u*Q,z*Q)for u,z in a]for x,a in start.items()}
 delta=Fr(0)
 for k in range(T+1):
  current=defaultdict(lambda:[0]*36)
  for x,a in v.items():
   d=coeff(a)
   n=5-m.R(x);l=len(x)
   for name,z in [('N',n),('F',F(x)),('R',R(x)),('P%d%d'%(n,l),1)]:
    assert 0<=z<=16
    current[name]=[p+z*q for p,q in zip(current[name],d)]
  for name,d in current.items():
   effects[(s*k,name)]=[round(Fr(h*H,Q**2))for h in d]
  if k<T:
   v=step(v,s)
   assert len(v)<=30000
   scale=4*Q**2
   def back(x):return (x+scale//2)//scale
   v={x:[(back(u),back(z)) for u,z in a]for x,a in v.items()}
   delta=tangent*delta+(tangent-1)+Fr(245,Q)
   error=max(error,delta)
# The diagonal observables are bounded by 16 (4 vertices max here).
assert 16*(2*error+error**2) < Fr(1,2*H)
print("Bound for each column in 2-norm",float(error))
def certify(obs,t,rank,sgn=0):
 keys=[(i,k)for i,k in effects if abs(i)<=t and sgn*i>=0 and k[0] in obs]
 A=[effects[key]for key in keys]
 keys+=['trace']; A+=[[H]*6+[0]*30]
 chosen=qr(np.array(A,dtype=float).T,pivoting=True,mode='economic')[2][:rank]
 cols=qr(np.array(A,dtype=float)[chosen],pivoting=True,mode='economic')[2][:rank]
 B=[[A[i][j] for j in cols]for i in chosen]
 D=2**32
 X=[[int(round(D*x))for x in row]for row in np.linalg.inv(np.array(B,dtype=float)/H)]
 res=max(sum(abs(D*H*int(i==j)-sum(X[i][k]*B[k][j]for k in range(rank)))for j in range(rank))for i in range(rank))
 bound=Fr(res+rank*max(sum(map(abs,row))for row in X),D*H)
 assert bound<1
 print(obs,sgn,t,"rows",[keys[i]for i in chosen],"columns",cols.tolist())
 print("rank >=",rank,"bound",bound,float(bound))
for case in [('P',9,26),('N',15,26),('NF',10,36),('NFR',9,36),('F',17,36),('NFR',15,36,1),('NFR',15,36,-1)]:
 certify(*case)

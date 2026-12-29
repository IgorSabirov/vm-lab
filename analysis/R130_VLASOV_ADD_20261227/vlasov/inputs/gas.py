"""The family of two hard-core vacancy streams. Python 3.10+, no dependencies."""
from itertools import product
from collections import Counter,defaultdict
from fractions import Fraction as F
import json
assert __debug__
def gap(w,periodic=True):
 n=len(w)
 return all(not(w[i] and w[(i+k)%n]) for i in range(n) for k in (1,2) if periodic or i+k<n)
def rot(w,s):
 s%=len(w); return w[s:]+w[:s]
def encode(A,B):
 n=len(A)
 return tuple((1-A[i])+2*(1-B[i])+4*A[i]*(B[i]+B[(i+1)%n])+8*B[i]*(A[i]+A[i-1]) for i in range(n))
def act(l,u,r,d=1):
 c=(2,1,9,6)
 return c[(c.index(u)+d*(int(l&3==3)-int(r&3==3)))%4] if u in c else u
def D(w,d=1):return tuple(act(x,y,z,d)for x,y,z in zip(rot(w,-1),w,rot(w,1)))
def Q(w):return tuple((x&10)|(y&5) for x,y in zip(w,rot(w,1)))
def inv(w):return D(tuple((x&10)|(y&5) for x,y in zip(w,rot(w,-1))),-1)
def M(w):return tuple((x&5)*2+(x&10)//2 for x in w)
def E(w):return tuple(int(a!=b)for a,b in zip(w,D(w)))
def testlocal():
 def s(x,y,i):return 1-x[i]+2*(1-y[i])+4*x[i]*(y[i]+y[i+1])+8*y[i]*(x[i]+x[i-1])
 allowed=[v for v in product(range(2),repeat=6) if gap(v,False)]
 contacts=set()
 for A,B in product(allowed,repeat=2):
  for i in (2,3):
   w=[s(A,B,k) for k in [i-1,i,i+1]]
   v=act(*w)
   assert M((v,))==(s(B,A,i),)
   line=int(A[i]*(B[i-1]+B[i+1])+B[i]*(A[i-1]+A[i+1]))
   assert line==int(v!=w[1]) and v&3==w[1]&3
   if line: contacts.add((*w,v))
  x=act(*[s(A,B,k) for k in (1,2,3)])
  y=act(*[s(A,B,k) for k in (2,3,4)])
  assert ((x&10)|(y&5))==s(A[1:],B,2)
 return dict(valid_pairs=len(allowed)**2,active=sorted(contacts))
def testcyclic(n):
 words=[x for x in product(range(2),repeat=n) if gap(x)]
 for A,B in product(words,repeat=2):
  w=encode(A,B);v=D(w)
  assert M(v)==encode(B,A)
  assert Q(v)==encode(rot(A,1),B) and inv(w)==encode(rot(A,-1),B)
 return len(words)**2
def db(k):
 a=[0]*(k*2+1)
 def rec(t,p):
  if t>k:
   if k%p==0: yield from a[1:p+1]
  else:
   a[t]=a[t-p];yield from rec(t+1,p)
   for j in range(a[t-p]+1,2):
    a[t]=j;yield from rec(t+1,t)
 return tuple(rec(1,1))
def run(k):
 u=db(k);assert len({rot(u,t)[:k] for t in range(len(u))})==len(u)==2**k
 A=tuple(z for v in u for z in ((1,0,0) if v else (0,)))
 B=rot(A,1);n=len(A)
 assert n==2**(k+1) and sum(A)*4==n
 w0=w=back=encode(A,B)
 assert set(w)<={1,2,3}
 Ecount=0;W=defaultdict(Counter);lag=[0,0]
 seenA=set();seenB=set()
 marks=[i for i in range(n) if B[i-1]]
 assert len(marks)*4==n
 assert all(not B[i] and not B[(i+1)%n] for i in marks)
 for t in range(n):
  assert w==encode(rot(A,t),B) and back==encode(rot(A,-t),B)
  z=D(w);e=tuple(int(a!=b)for a,b in zip(w,z))
  assert M(z)==encode(B,rot(A,t))
  Ecount+=sum(e)
  for i,v in enumerate(w):
   if v==2 and z[i]==6:seenA.add((i+t)%n);seenB.add((i-1)%n)
  for i in marks:
   assert e[i]==A[(i+t)%n]
   W[w[i-1],w[i],w[(i+1)%n]][A[(i+t-3)%n]]+=1
   for j in (1,2):lag[j-1]+=e[i]*A[(i+t-j)%n]
  w=Q(z);back=inv(back)
 assert seenA=={i for i in range(n) if A[i]} and seenB=={i for i in range(n) if B[i]}
 assert w==back==w0
 N=len(marks)*n
 assert Ecount==n*n//4 and lag==[0,0]
 # If the preceding two left vacancies were absent, the older bit is equiprobable.
 half=0
 for ctx,ct in W.items():
  if ct[1]:
   assert ct[0]==ct[1]
   half+=ct.total()
 assert 2*half==N
 return dict(k=k,n=n,whole_activation_count=Ecount,right_writers=len(marks),
  writer_samples=N,ambiguous_samples=half,hidden_bit_entropy=str(F(half,N)),
  lag_counts=lag,frequencies=[[*ctx,ct[0],ct[1]] for ctx,ct in sorted(W.items())])
def pair(h):
 s=-h-2
 def state(k,i,t):
  def a(x):return int(x==k or (x>=0 and x%3==0))
  x=a(i+t);y=a(i+1)
  return 1-x+2*(1-y)+4*x*(y+a(i+2))+8*y*(x+a(i+t-1))
 def event(k):
  w=tuple(state(k,i,s)for i in (-1,0,1))
  return [*w,act(*w)]
 for t in range(50):
  assert all(state(s,i,t)==state(s-1,i,t) for i in range(-h,h+1))
 p,q=event(s),event(s-1)
 assert p[1]!=p[3] and q[1]==q[3]
 return dict(radius=h,where=s,with_event=p,without_event=q)
if __name__=="__main__":print(json.dumps(dict(local=testlocal(),cyclic={n:testcyclic(n) for n in range(1,12)},pairs=[pair(h)for h in [1,2,4,8,16]],words=[run(k) for k in range(5,10)]),indent=2))

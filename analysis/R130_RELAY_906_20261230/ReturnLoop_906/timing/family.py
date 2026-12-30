"""Proof by affine recurrences of tagged configurations. x_i are measured from the sole B in traversal orientation."""
from dataclasses import dataclass
import induct
induct.setlaw("G")
@dataclass(frozen=True)
class A:
 a:int=0
 b:int=0
 c:int=0
 def __neg__(p):return A(-p.a,-p.b,-p.c)
 def __add__(p,q):
  if type(q) is int:q=A(q)
  return A(p.a+q.a,p.b+q.b,p.c+q.c)
 __radd__=__add__
 def __sub__(p,q):return p+-q
 def __rsub__(p,q):return q+-p
 def __mul__(p,q):assert type(q) is int;return A(q*p.a,q*p.b,q*p.c)
 __rmul__=__mul__
 def __lt__(p,q):
  d=p-q
  if d.a<0:assert d.b<=0 and d.c<=0,(p,q);return True
  assert d.b>=0 and d.c>=0,(p,q)
  return False
 def __eq__(p,q):
  d=p-q
  if d.a==0:assert not d.b and not d.c,(p,q);return True
  assert d.a*d.b>=0 and d.a*d.c>=0,(p,q)
  return False
 def __mod__(p,q):assert q==2 and p.b%2==p.c%2==0;return p.a%2
 def __repr__(p):return str(p.a)+('%+dm'%p.b if p.b else '')+('%+dk'%p.c if p.c else '')
def walk(z,s,T):
 t=A(0);e=[];d=[];r=0
 while t<T:
  l,x,c=z
  y,w=x[:2];assert y!=w and x[2]==0
  for i in range(2):
   d0=x[i];a,b=c[i],c[2]
   if d0==0 and not a==b==(2 if s>0 else 1) or (d0==1 and a==b==(2 if s>0 else 1) and x[1-i]!=0):e.append((t,i,a,b))
  h,z,ch=induct.tick(z,2,s)
  if any(ch):d.append((t,ch))
  r+=1;t+=h
 assert t==T
 return z,e,d,r
def X(n,s):return (n,(A(1),A(2),A()),(1,2,2)) if s>0 else (n,(n-2,n-3,A()),(2,1,1))
def Y(n,k,s):
 if s>0:return (n+1+2*k,(n-1,A(1),A()),(2,1,1))
 return (n+4+4*k,(A(1),n+2+2*k,A()),(1,2,3))
def expect(z,s,T,target,a0,a1,label):
 z1,e,d,r=walk(z,s,T)
 assert z1==target,(z1,target)
 assert [t for t,i,a,b in e if i==0]==a0
 assert [t for t,i,a,b in e if i==1]==a1
 assert all(c[0]+c[1]+c[2]+c[3]==1 for _,c in d)
 def listtimes(l):return ' '.join(map(str,l))
 rows.append((label,s,str(z[0]),r,T,str(target[0]),listtimes(a0),listtimes(a1),
  ' '.join(str(t)+'@'+('out+','in+','out-','in-')[c.index(1)] for t,c in d)))
 return d
def prove(out):
 # f(t) = (a,b,c) denotes the affine integer a+b*m+c*k with independent parameters m,k>=0.
 for n in (A(3),A(5),A(7,2)):
  k=A(0,0,1)
  a=expect(X(n,1),1,5*n+1,Y(n,A(),1),[1,n,2*n-1,3*n-1,4*n-1,5*n-1],[2,n+1,2*n+1,3*n+1,4*n+1],'odd head')
  assert [(t,c.index(1))for t,c in a]==[(n,3),(2*n,1),(4*n-1,0)]
  expect(Y(n,k,1),1,3*n+8+6*k,Y(n,k+1,1),[n,2*n+2+2*k,3*n+4+4*k],[2,n+4+2*k,2*n+6+4*k],'odd return')
  expect(X(n,-1),-1,3*n+4,Y(n,A(),-1),[n-1,2*n+2],[n-2,2*n-1,3*n+2],'odd head')
  expect(Y(n,k,-1),-1,3*n+19+12*k,Y(n,k+1,-1),[1,n+6+4*k,2*n+13+8*k],[n+3+2*k,2*n+8+6*k,3*n+15+10*k],'odd return')
 for n in (A(4),A(6,2)):
  expect(X(n,1),1,3*n+3,X(n+2,1),[1,n+2,2*n+3],[2,n+3,2*n+4],'even return')
 # Marked order is reversed at this one transition.
 expect(X(A(3),1),1,12,(A(4),(A(2),A(1),A()),(2,1,2)),[1,3,5,8,11],[2,4,7,10],'odd to even')
 with open(out/'symbolic.csv','w') as f:
  t=csv.writer(f,lineterminator='\n')
  t.writerow('case sign L0 compressed_steps ticks L1 A0B A1B edits'.split())
  t.writerows(rows)
 print(len(rows),'symbolic branches, m and k independently nonnegative')
if __name__=='__main__':
 import csv,sys
 from pathlib import Path
 assert __debug__
 rows=[];prove(Path(sys.argv[1]))

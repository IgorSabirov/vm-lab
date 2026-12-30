import itertools as it
import dense
from functools import lru_cache
dense.law='G'
words={'A':'111111221212222222112121','B':'111112111121222221222212'}
def shots():
 for p in ('7BC','46980'):
  z=dense.parse(p)
  for colors in it.product((1,4,5),repeat=6):
   c=iter(colors)
   w=tuple(((next(c) if a!=None else 0)+2*(next(c) if b!=None else 0),a,b) for _,a,b in z)
   for j in range(3):yield p,w,j
 for key,s in words.items():
  z=tuple(dense.parse(s))
  for j in range(12):yield key,z,j
@lru_cache(maxsize=120000)
def advance(z,s):
 pre,res=dense.step(z,s)
 splits=sum(m in (3,12) for m,a,b in pre)
 merges=len(pre)+splits-len(res)
 # Compare named split and merge operations, independent of the origin.
 acts=[]
 for i,(m,a,b) in enumerate(pre):
  n,an,bn=pre[(i+1)%len(pre)]
  if m in (3,12):acts.append(('split',m,a,b))
  if (m,n)==(1,2):acts.append(('merge',3,a,bn))
  if (m,n)==(8,4):acts.append(('merge',12,an,b))
 assert len(acts)==splits+merges
 return tuple(res),(splits,merges,tuple(sorted(acts)))
def tick(z,s,j,read):
 if s==1:z,geom=advance(z,s)
 i=next(i for i,(_,a,b) in enumerate(z) if a==j)
 m,a,b=z[i];u=m&5;w=(m&10)>>1
 active=b!=None and u!=w
 if active and read:z=z[:i]+((w+2*u,a,b),)+z[i+1:]
 if s==-1:z,geom=advance(z,s)
 return z,geom,int(active)
def name(z):
 return ''.join('%X'%m for m,_,_ in z)
def canon(z):
 i=next(i for i,(_,a,b) in enumerate(z) if b==0)
 return name(z[i:]+z[:i])

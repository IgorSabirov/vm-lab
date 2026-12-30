from sets import *
from itertools import permutations
from collections import Counter
import sys
def col(m,j):return ((m>>j)&1)+2*((m>>(j+2))&1)
def mask(a,b):return (a&1)+2*(b&1)+2*(a&2)+4*(b&2)
def hx(w):return ''.join(format(m,'X') for m in w)
def fmt(w):return hx(m for m,x in w)
def balanced(w):
 return all(sorted(col(m,j)for m,x in w if col(m,j))==[1,2,3]for j in (0,1))
def anchors():
 z=set()
 for p in permutations((1,2,3)):
    x=[mask(i,j)for i,j in enumerate(p,1)]
    for y in [x]+([[m for m in x if m!=12]+[4,8]]if 12 in x else []):
      z.update(u for u in permutations(y) if u[0]==min(y))
 return sorted(x for x in z if 3 in x or 15 in x or len(x)==3 and 12 not in x)
def band(w):return tuple((m,primitive(len(w),i))for i,m in enumerate(w))
def joining(w,g,idx,cut):
 if not idx:yield set(),g;return
 k,*rest=idx
 for b,h in choose(cut(w[k][1]),g):
   for joins,f in joining(w,h,rest,cut):
      if not b:joins.add(k)
      yield joins,f
def contract(w,join):
 return tuple((w[i][0]|m,x)if i in join else (m,x)for i,((m,x)) in enumerate(w[1:]+w[:1])if (i+1)%len(w)not in join)
def I(w,g):
 n=len(w);k=[i for i,(m,x)in enumerate(w)if (m,w[(i+1)%n][0])in ((1,2),(8,4))]
 zero=(0,)*len(w[0][1])
 for j,h in joining(w,g,k,lambda x:x):
    u=[]
    for i,(m,x) in enumerate(w):
       if i in j:continue
       if (i-1)%n in j:u.append((w[i-1][0]|m,x));continue
       if m==3:u.append((1,zero));m=2
       if m==12:u.append((8,zero));m=4
       u.append((m,x))
    yield tuple(u),h
def Q(w,g,s):
 # flatten terms in shifted order
 u=[];zero=(0,)*len(w[0][1])
 for m,x in w:
   a,b=(m&5,m&10)if s>0 else(m&10,m&5)
   if a and b:u.extend([(a,sub(zero,1),0),(b,x,1)])
   else:u.append((a|b,x,int(bool(b))))
 v=tuple((m,add(x,u[(i+1)%len(u)][2]-r))for i,(m,x,r)in enumerate(u))
 k=[i for i,(_,_,r)in enumerate(u)if r and not u[(i+1)%len(u)][2]]
 for j,h in joining(v,g,k,lambda x:add(x,1)):yield contract(v,j),h
def L(w,s):
 u=[]
 for m,x in w:
   z=((m&3)<<2)|(m>>2)
   if s and m&5 and m&10:z^=m&(12 if s>0 else 3)
   u.append((z,x))
 return tuple(u)
def full(w,g,s):
 if s==1:
   for u,h in I(w,g):
    for v,j in Q(u,h,1):yield L(v,1),j
 else:
   for u,h in Q(L(w,-1),g,-1):yield from I(u,h)
def edges(w,s):
 a=5 if s>0 else 10
 return [i for i,(m,x)in enumerate(w)if not m&a and w[(i+1)%len(w)][0]&a]
def minimum(w,idx,g):
 if len(idx)==1:yield idx[0],g;return
 i=idx[0]
 for j,h in minimum(w,idx[1:],g):
   x=sub(w[i][1],w[j][1])
   if not any(x[:-1]):yield (i if x[-1]<=0 else j),h;continue
   for b,f in split((ex(x)+'<=0',ex(x)+'>0'),h,len(x)-1):yield (i if not b else j),f
def nexts(w,g,s):
 if any(m&5 and m&10 for m,x in w):
   yield from full(w,g,s);return
 # require no outward merge before jumping
 for j,h in joining(w,g,[i for i,(m,x)in enumerate(w)if (m,w[(i+1)%len(w)][0])==((1,2)if s==1 else (8,4))],lambda x:x):
   if j:yield from full(w,h,s);continue
   inc=edges(w,s);out=edges(w,-s)
   for i,q in minimum(w,inc,h):
     d=w[i][1]
     for b,p in choose(d,q):
       if not b:yield from full(w,p,s);continue
       # backward: inverse Q brings a pair to distance 1 at final step; I can merge on that cut!
       if s<0:
          d1=sub(d,1)
          for b1,r in choose(d1,p):
             if not b1:yield from full(w,r,s);continue
             for a,t in parity(d1,r):
               v=tuple((m,sub(x,d1)if k in inc else add(x,d1)if k in out else x)for k,(m,x)in enumerate(w))
               yield L(v,0)if a else v,t
       else:
          for a,t in parity(d,p):
            v=tuple((m,sub(x,d)if k in inc else add(x,d)if k in out else x)for k,(m,x)in enumerate(w))
            yield L(v,0)if a else v,t
def same(w,v,g):
 m=fmt(w);n=fmt(v)
 if len(w)!=len(v)or m not in n+n:return False
 for i in range(len(w)):
   u=v[i:]+v[:i]
   if fmt(u)!=m:continue
   for (_,x),(_,y)in zip(w,u):
      if x!=y and possible(len(x)-1,g+(ex(sub(x,y))+'!=0',)):break
   else:return True
 return False

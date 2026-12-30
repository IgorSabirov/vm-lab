"""Dense mask implementation, oriented ring, carried labels. Auxiliary bits are never inputs to the rule."""
import dense as d,induct as a,discover as dd
from pathlib import Path
from collections import Counter
import csv,itertools,math,sys,json
a.setlaw('G')
assert __debug__
out=Path('results')
X,Y='2000001455105005','2000001155405005'
src=(6,7,8,9,10,12,15)
dst=(8,11,12,15,1,2,6)
exchanges=((1,12),(6,11))
def rot(w,j):return w[j:]+w[:j]
def canon(w):return min(rot(w,j) for j in range(len(w)))
def anchor(z):return rot(z,next(i for i,(m,u,v)in enumerate(z)if v==0))
def word(z):return ''.join('%X'%m for m,i,j in z)
def lab(z):return tuple((i,j)for m,i,j in anchor(z))
def geom(z):return ''.join(str(bool(m&5)+2*bool(m&10))for m,i,j in anchor(z))
def move(z,t):
 for _ in range(abs(t)):z=d.step(z,1 if t>0 else -1)[1]
 return z
def table(name,header,rows):
 with open(out/(name+'.csv'),'w',newline='') as f:
  c=csv.writer(f,lineterminator='\n')
  c.writerow(header.split());c.writerows(rows)
def H(w,k):
 v=sorted(Counter((w+w)[i:i+k]for i in range(len(w))).values())
 return v,math.log2(len(w))-sum(t*math.log2(t)for t in v)/len(w)
def kick(z):
 # Involution on disjoint intervals between B ports. Anchor, shape and inverse branch use occupancy only.
 n=len(z);y=z[:]
 for i,(m,u,v) in enumerate(z):
  if not m&10 or any(z[(i+j)%n][0]&10 for j in range(1,16)):continue
  pos=lambda j:(i+j)%n
  cells=tuple(j for j in range(1,16)if z[pos(j)][0]&5)
  if cells not in (src,tuple(sorted(dst))):continue
  undo=cells!=src
  def swap():
   for j,k in exchanges:
    w,f,g=y[pos(j)];r,b,c=y[pos(k)]
    y[pos(j)]=(r,f,g);y[pos(k)]=(w,b,c)
  if undo:swap()
  fr,to=(dst,src) if undo else (src,dst)
  a0=[y[pos(j)]for j in fr]
  for j in fr:y[pos(j)]=(0,None,None)
  for j,l in zip(to,a0):y[pos(j)]=l
  if not undo:swap()
 return y
def clocks(z,s):
 T=[];E=[];acts=[]
 for (m,i,j),(n,u,v)in zip(z,rot(z,1)):
  if i!=None and j!=None:
   T.append((i,j))
   if m!=(12 if s>0 else 3):E.append((i,j))
   if m in (3,12):acts.append((m,i,j))
  if (m,n)==(8,4):
   acts.append((-12,u,j))
   if s>0:E.append((u,j))
  if (m,n)==(1,2):
   acts.append((-3,i,v))
   if s<0:E.append((i,v))
 return tuple(map(lambda p:tuple(sorted(p)),(T,E,acts)))
def systems():
 x,y=d.parse(X),d.parse(Y);return x,y,kick(x),kick(y)

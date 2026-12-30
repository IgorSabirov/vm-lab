"""Verify the threshold witnesses by a separate dense masks simulation."""
import csv,functools
from pathlib import Path
import dense as d
d.law="G"
def read(f):return list(csv.DictReader(Path(f+'.csv').open()))
def J(x):
 return [(((m&5)<<1)+((m&10)>>1),b,a)for m,a,b in x[:1]+x[:0:-1]]
def Q_right_B(z,s):
 return [((m&5)|(u&10),a,b)for j,(m,a,_)in enumerate(z)for u,_,b in [z[(j-s)%len(z)]]]
def step_J(z,s):
 if s>0:return z,d.L(Q_right_B(d.I(z),1),1)
 x=Q_right_B(d.L(z,-1),-1)
 return x,d.I(x)
def aligned(z):
 j=next(i for i,(m,a,b)in enumerate(z)if a==0)
 return z[j:]+z[:j]
def word(z):return ''.join('%X'%m for m,a,b in z)
def obs(z,s):
 q13=q31=ya=yb=0;E=set()
 for k,(m,a,b)in enumerate(z):
  if m==11:q13=1
  if m==7:q31=1
  if m&4 and m&2:ya|=1<<a
  if m&8 and m&1:yb|=1<<b
  if a!=None and b!=None and m!=(12 if s>0 else 3):E.add((a,b))
  h,u,v=z[(k+1)%len(z)]
  if s>0 and (m,h)==(8,4):E.add((u,b))
  if s<0 and (m,h)==(1,2):E.add((a,v))
 return q13,q31,ya,yb,E
@functools.lru_cache(None)
def series(w,b):
 start=[(m,a,None if j==None else(j+b)%3)for m,a,j in d.parse(w)]
 result={};period=0
 for s in (1,-1):
  a=start;t=J(a)
  for i in range(160):
   n=len(a);x,a=d.step(a,s);y,t=step_J(t,s)
   assert aligned(J(x))==aligned(y) and aligned(J(a))==aligned(t)
   if s==1 and not period and aligned(a)==start:period=i+1
   q,h,ya,yb,E=obs(x,s)
   assert obs(y,s)==(h,q,yb,ya,{(j,k)for k,j in E})
   result[i if s>0 else -i-1]=(s*(len(a)-n),ya,yb,q,h,int((0,2)in E))
 return result,period,word(J(start))
def val(point,m,q,e):
 D,a,b,k,h,v=point
 z={'Y_A':bool(a),'Y_B':bool(b),'Y_sym':bool(a or b),'Y_A2':bool(a&4)}[m]
 return D,z,(k if q==13 else h)^(v and e)
def verify():
 A,B=read('radii'),read('reflected_radii')
 assert len(A)==len(B)==20
 for a,b in zip(A,B):
  assert [a[k]for k in ('limit','in_U','total','h13','h31')]==[b[k]for k in ('limit','in_U','total','h31','h13')]
 W=read('witnesses');M=read('reflected_witnesses')
 assert len(W)==len(M)==40
 for i,r in enumerate(W):
  n,m,q,e=r['limit'],r['mode'],int(r['q']),int(r['E'])
  g=M[i^1]
  assert all(r[k]==g[k]for k in ('limit','E','first_time','first_word','second_word','b1','b2','Jfirst','Jsecond'))
  assert int(g['q'])==44-q
  x,p,a=series(r['first_word'],int(r['b1']))
  y,k,b=series(r['second_word'],int(r['b2']))
  assert (a,b)==(r['Jfirst'],r['Jsecond'])
  assert not (p and k)
  t=next(j for z in range(160)for j in(z,-1-z) if val(x[j],m,q,e)!=val(y[j],m,q,e))
  assert t==int(r['first_time'])
  assert int(A[i//2]['h'+str(q)])==(t+1 if t>=0 else -t)
 print('20 radius rows and 40 witness pairs verified in both orientations.',series.cache_info().misses,'labelled words.')
if __name__=='__main__':verify()

import law,second as m
from itertools import product
from collections import defaultdict,Counter
def metrics(w):
 h=[(j>>2).bit_count() for j in w]
 l=[(j&3).bit_count() for j in w]
 return (len(w),5-len(w)-sum(h),sum(x*y for x,y in zip(h,l[1:]+l[:1])),sum(x*y for x,y in zip(l,h[1:]+h[:1])))
def starts():
 for n in [3,4]:
  for w in product(range(16),repeat=n):
   if law.counts(tuple(enumerate(w)))!=(2,2) or metrics(w)[1]!=0: continue
   k=[]
   if w[0]&4:k.append(('A',(w[0]^1,)+w[1:]))
   if w[0]&8:k.append(('B',(w[0]^2,)+w[1:]))
   if w[0]!=w[1]:k.append(('swap',(w[1],w[0])+w[2:]))
   for name,z in k:
    if metrics(w)!=metrics(z): yield w,z,name
def trace(w,s,N):
 m.r=law.Ring(law.word(tuple(enumerate(w))))
 v={m.r.start:1};res=[]
 for j in range(N+1):
  dist=defaultdict(float)
  for x,a in v.items():dist[metrics(tuple(z for _,z in x))]+=abs(a)**2
  if j==N:break
  marked={(x,0):a for x,a in v.items()}
  for op in ('NJIQPS' if s==1 else 'SPQIJN'):
   nex=defaultdict(complex)
   for (x,e),a in marked.items():
    p=e
    if op==('J' if s==1 else 'I'):p+=sum(bool(z&5 and z&10) and z!=(12 if s>0 else 3)for _,z in x)
    for y,b in m.terms(x,op,s,.5):
     q=p
     if op==('I' if s==1 else 'J'):q+=sum(z==(12 if s>0 else 3)for _,z in y)
     nex[y,q]+=a*b
   marked=nex
  v=defaultdict(complex)
  clock=defaultdict(float)
  for (x,e),a in marked.items():
   v[x]+=a;clock[e]+=abs(a)**2
  res.append((dist,clock))
 return res
def canon(w): return min(w[k:]+w[:k] for k in range(len(w)))
def eq(d,d2):return all(abs(d.get(i,0)-d2.get(i,0))<1e-12 for i in set(d)|set(d2))
def hx(w):return ''.join('%X'%i for i in w)
if __name__=='__main__':
 from functools import lru_cache
 @lru_cache(None)
 def tr(w,s):return trace(w,s,9)
 grp=defaultdict(dict)
 print(len(list(starts())))
 for w,z,k in starts():
  t=[]
  for s in (1,-1):
   r1=tr(canon(w),s)
   r2=tr(canon(z),s)
   t+=[''.join(('Y' if eq(a,b)and eq(c,d) else 'y' if eq(a,b) else '.' )for (a,c),(b,d) in zip(r1,r2))]
  g=(tuple(sorted(w)),k,w[:(2 if k=='swap' else 1)])
  grp[g][hx(w)+'-'+hx(z)]=tuple(t)
 print('groups',len(grp))
 for g,matrix in grp.items():
  if len(set(matrix.values()))>1 and any('YY' in ''.join(v) for v in matrix.values()): print(g,matrix)

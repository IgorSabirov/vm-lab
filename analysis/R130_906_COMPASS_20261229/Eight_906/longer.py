from law import *
from itertools import product,combinations
from collections import defaultdict
from fractions import Fraction as F
import sys,json
def D(z):
 return any(q in (3,12) or (q,z[(i+1)%len(z)][1]) in ((1,2),(8,4)) for i,(_,q) in enumerate(z))
def word(i=0,j=0,k=0,c=3,m=3):
 d=2*m+2*i;e=4*m+j;f=7*m+k
 return ''.join('%X'%({d+f:4,0:10,d+f+e:[0,1,4,5][c],f:8}.get(u,0))for u in range(18*m))
def run(law,mode,h,sign):
 if mode=='c':starts=[word(c=c)for c in (1,2,3)]
 elif mode=='all':starts=[word(*x)for x in product(range(3),repeat=3)]
 else:starts=[word(**{mode:i})for i in range(3)]
 R=Ring(starts[0]);V=[{tuple((i,int(s,16))for i,s in enumerate(w)):E}for w in starts]
 data=[];anybasis={};dd={};other=set();nr=len(V);sh=0
 for t in range(h+1):
  den=256**t
  assert all(sum(norm(v)for v in q.values())==den for q in V)
  full=defaultdict(dict)
  for i,q in enumerate(V):
   for z,x in q.items():full[z][i]=x
  eff=defaultdict(lambda:O)
  for z,v in full.items():
   if len(v)>1:
    for i,j in combinations(v,2):other.add((i,j))
   if D(z):
    for i,j in product(v,repeat=2):
     eff[i,j]=add(eff[i,j],mul(conj(v[i]),v[j]))
  row=[eff[i,i][0]-eff[nr-1,nr-1][0]for i in range(nr-1)]
  row+=[2*q for i,j in combinations(range(nr),2) for q in eff[i,j]]
  ok=append_rank(dd,[(q,0)for q in row]) if any(row) else False
  data.append([sign*t,len(dd),len(other),len(full),ok,[str(F(x,den)) for x in row]if any(row)else []])
  if t==h:break
  def step(q):
   nxt=defaultdict(lambda:O)
   for z,x in q.items():
    for y,b in R.edges(z,law,sign):nxt[y]=add(nxt[y],mul(x,b))
   return {y:x for y,x in nxt.items() if x!=O}
  V=[step(q)for q in V]
  assert len(full)<50000
 return data
def single(law,mode,h):
 a=run(law,mode,h,1);b=run(law,mode,h,-1)
 dd={};both=[]
 for y in [z for p in zip(a,b)for z in p]:
  if y[5]:
   row=[F(w)for w in y[5]]
   d=max(q.denominator for q in row)
   if append_rank(dd,[(int(d*q),0)for q in row]):both.append(y[0])
 print(law,mode,[y[0] for y in a if y[4]],[y[0]for y in b if y[4]],both,'overlap',a[-1][2],b[-1][2],a[-1][3],b[-1][3],flush=True)
 json.dump(dict(forward=a,backward=b,both=both),open('%s_%s_big.json'%(law,mode),'w'))
if __name__=='__main__':single(sys.argv[1],sys.argv[2],int(sys.argv[3]))

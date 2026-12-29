"""Exact sampling at equal time or total passage budget from certified integer calendars."""
from pathlib import Path
import math,sys,json,csv,collections
from fractions import Fraction as F
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base/'review/auditdiv/engine'))
from affine import tick,start
from covers import parse,step
out=Path(sys.argv[1]) if len(sys.argv)>1 else base/'data'
def advance(z,p,s,t):
 while t>0:
  dt,y,_=tick(z,p,s)
  if dt>t:
   # A cut inside a quiet free flight leaves length unchanged.
   assert z[0]==y[0];return z[0],None
  t-=dt;z=y
 return z[0],z
class Series:
 def __init__(self,records):
  r=records[0];_,self.w,self.s,_,_=r['key']
  self.p,z=start(self.w,self.s);self.M=len(z[1]);self.P=self.p*(self.M-self.p)
  self.a,self.b,self.d,self.g=[r[k]for k in ('anchor','b','d','g')]
  assert self.P==len(records) and all(all(x[k]==r[k]for k in ('anchor','b','d','g'))for x in records)
  self.K=F(self.g**2,self.d)
  self.j0=sum(len(r['preE']) for r in records)
  self.phases=[(u,v)for r in records for u,v,_ in r['E']]
  self.H=len(self.phases)
  assert self.H*self.g==self.d*self.P
  self.x=advance(z,self.p,self.s,self.a)[1];self.y=advance(self.x,self.p,self.s,self.b)[1]
  assert self.y[0]-self.x[0]==self.g and self.y[2]==self.x[2]
  def valid(k):
   return (self.x[0]+k*self.g,tuple(i+k*(j-i)for i,j in zip(self.x[1],self.y[1])),self.x[2])
  self.state=valid
  assert advance(valid(2),self.p,self.s,self.b+2*self.d)[1]==valid(3)
 def t0(self,k):return self.a+k*self.b+self.d*k*(k-1)//2
 def probe(self,T,by):
  if by=='J':
   assert T>self.j0
   k,r=divmod(T-1-self.j0,self.H)
   t=self.t0(k)+sorted(u+k*v for u,v in self.phases)[r]+1
  else:
   assert T>=self.a
   l,r=0,1
   while self.t0(r)<=T:r*=2
   while r-l>1:
    k=(l+r)//2
    if self.t0(k)<=T:l=k
    else:r=k
   k=l;t=T
  offset=t-self.t0(k)
  j=self.j0+k*self.H+sum(u+k*v<offset for u,v in self.phases)
  if by=='J':
   assert j>=T and j-sum(u+k*v==offset-1 for u,v in self.phases)<T
  u=advance(self.state(k),self.p,self.s,offset)[0]
  return t,j,u,math.log2(math.comb(2*u,self.M))
 def check(self):
  z=parse(self.w);j=0
  for t in range(1025):
   if t>=self.a:
    assert self.probe(t,'t')[:3]==(t,j,len(z))
    if j>self.j0 and j!=old:assert self.probe(j,'J')[:3]==(t,j,len(z))
   y,z=step(z,self.s);old=j
   for i,(m,a,b)in enumerate(y):
    if a!=None and b!=None and m!=(12 if self.s==1 else 3):j+=1
    if (m,y[(i+1)%len(y)][0])==((8,4) if self.s==1 else (1,2)):j+=1
def main():
 records=collections.defaultdict(list)
 for line in (base/'review/auditdiv/out/calendars.jsonl').open():
  r=json.loads(line);records[tuple(r['key'][1:3])].append(r)
 with (out/'capacity.csv').open('w')as f:
  wri=csv.writer(f,lineterminator='\n')
  wri.writerow('word P M k_plus k_minus by budget t_plus J_plus u_plus SB_plus t_minus J_minus u_minus SB_minus delta_bits limit_bits'.split())
  for w in ['906','0132','0231','0123','0312','2330','2303']:
   a,b=[Series(records[w,s])for s in (1,-1)]
   for v in a,b:v.check()
   for by,exps in [('t',[16,18,20,24,32,40,48]),('J',[16,18,20,24,28,32])]:
    limit=a.M*math.log2(a.K/b.K)/(2 if by=='t'else 1)
    for exp in exps:
     n=2**exp
     x,y=[v.probe(n,by)for v in [a,b]]
     row=[w,a.P,a.M,a.K,b.K,by,n,*x,*y,x[-1]-y[-1],limit]
     wri.writerow([round(v,10)if type(v)==float else v for v in row])
     if w=='906'and exp in (20,48,32):print(row)
    assert abs(x[-1]-y[-1]-limit)<.005
if __name__=='__main__':main()

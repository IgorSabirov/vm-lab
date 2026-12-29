"""Two clocks without look-ahead. Forecast and phase certification are not part of the meter."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import csv,json,sys
base=Path(__file__).resolve().parent
out=Path(sys.argv[1]) if len(sys.argv)>1 else base/'data'
class Online:
 def __init__(self):self.a=self.b=None
 def receive(self,t):
  assert self.b is None or t>self.b
  self.a,self.b=self.b,t
 def estimate(self):
  if not self.a:return None
  return F((self.b-self.a)**2,2*self.a)
def event(c,j):
 i=j-len(c['preE'])
 if i<0:return c['preE'][j][0]
 k,r=divmod(i,len(c['E']));v,u,_=c['E'][r]
 return c['anchor']+k*c['b']+k*(k-1)//2*c['d']+v+k*u
def clock(c,t):
 # binary search only supplies data to the instant t. The estimator itself sees just two marks.
 lo=-1;hi=1
 while event(c,hi)<t:lo=hi;hi*=2
 while hi>lo+1:
  j=(hi+lo)//2
  if event(c,j)<t:lo=j
  else:hi=j
 z=Online()
 for j in range(max(0,lo-1),lo+1):z.receive(event(c,j))
 return z.estimate()
def sgn(x):return int(x>0)-int(x<0)
def truth(c):return F(c['g']**2,c['d'])if c['d'] else F()
def main():
 logs={tuple(c['key'][1:]):c for c in map(json.loads,(base/'review/auditdiv/out/calendars.jsonl').open())}
 pairs=[(x,(w,-1,a,b)) for x in logs for w,s,a,b in [x]if s==1 and (w,-1,a,b)in logs]
 assert len(pairs)==389
 with (out/'online.csv').open('w')as f:
  o=csv.writer(f,lineterminator='\n');o.writerow('t group pairs unavailable correct opposite false_tie false_sign'.split())
  for i in [6,8,10,12,14,16,18,20,24,32,48]:
   t=2**i;ct=Counter()
   for a,b in pairs:
    l,r=logs[a],logs[b];x=truth(l);y=truth(r)
    true=sgn(x-y);z='different' if true else 'same_positive' if x else 'both_periodic'
    u=clock(l,t);v=clock(r,t)
    obs=None if u==None or v==None else sgn(u-v)
    typ=0 if obs==None else 1 if obs==true else 2 if obs*true<0 else 3 if not obs else 4
    ct[z,typ]+=1
   for z in ['different','same_positive','both_periodic']:
    counts=[ct[z,k]for k in range(5)];o.writerow([t,z,sum(counts),*counts])
if __name__=='__main__':main()

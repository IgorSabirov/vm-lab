"""Dead zone t^(-1/4) in natural ticks. An explicit sufficient bound for every t,
computed from a tail certificate. The online rule never sees the bound."""
from online import *
from math import isqrt
def ceilroot(x):
 q=isqrt(int(x))
 return q+(q*q<x)
def bound(c):
 h=len(c['E']);pre=len(c['preE']);kappa=truth(c);d=c['d'];b=c['b']
 # for t>=start, both retained events are at or after block 2
 start=event(c,pre+2*h+1)+1
 C=0
 for j in range(pre,pre+h):
  def values(k):
   i=j+h*k
   x,y,z=[event(c,i+r)for r in range(3)]
   return (y-x)**2-2*kappa*x,z
  (q0,z0),(q1,z1),(q2,z2)=[values(k)for k in range(3)]
  assert q0-2*q1+q2==0 and z2-2*z1+z0==d
  # z = d*k^2/2 + v*k + z0 <= D*k^2 for k>=2
  D=F(d,2)+abs(z1-z0-F(d,2))/2+F(z0,4)
  if d:
   # x>=d*k^2/4, |q|<=(|q1-q0|+|q0|/2)*k
   c2=D*(2*abs(q1-q0)+abs(q0))**2/(d*d)
  else:
   assert q1==q0
   # x>=b*k
   c2=D*q0**2/(4*b*b)
  C=max(C,ceilroot(c2))
 return start,C
def main():
 logs={tuple(c['key'][1:]):c for c in map(json.loads,(base/'review/auditdiv/out/calendars.jsonl').open())}
 pairs=[(x,(w,-1,a,b))for x in logs for w,s,a,b in [x]if s==1 and (w,-1,a,b)in logs]
 windows=[2**i for i in (6,8,10,12,14,16,18,20,24,32,48)]
 stats=Counter();T=0
 with (out/'certified.csv').open('w')as f:
  o=csv.writer(f,lineterminator='\n');o.writerow('word A B k_plus k_minus start C_plus C_minus after'.split())
  for l,r in pairs:
   a,b=logs[l],logs[r];k=truth(a);m=truth(b);delta=k-m;target=sgn(delta)
   u,C=bound(a);v,D=bound(b)
   # if equal, C+D <= t^(1/4). Otherwise impose tau < gap/2 and Ctotal/sqrt(t) < gap/2.
   safe=max(u,v,1+int((2/abs(delta))**4),1+int((2*(C+D)/abs(delta))**2)) if delta else max(u,v,(C+D)**4)
   T=max(T,safe);o.writerow([l[0],l[2],l[3],k,m,max(u,v),C,D,safe])
   for t in set(windows+[safe]):
    x,y=clock(a,t),clock(b,t)
    if t>=u:assert (x-k)**2*t<=C*C
    if t>=v:assert (y-m)**2*t<=D*D
    z=0 if (x-y)**4*t<=1 else sgn(x-y)
    if t>=safe:assert z==target
    if t in windows:
     stats[t,('ok'if z==target else 'miss'if not z else 'false'if not target else 'wrong')]+=1
     stats[t,'guaranteed']+=t>=safe
 print('largest sufficient time',T)
 with (out/'threshold.csv').open('w')as f:
  o=csv.writer(f,lineterminator='\n');o.writerow('t ok miss false wrong guaranteed'.split())
  for t in windows:
   counts=[stats[t,z]for z in ('ok','miss','false','wrong','guaranteed')]
   assert sum(counts[:4])==len(pairs)
   o.writerow([t,*counts])
if __name__=='__main__':main()

"""Independent register control, using the same gate law as K_E and FlowAudit."""
import second as m, law
from collections import defaultdict
from math import sqrt
def advance(v,s,record):
 for op in ('NJIQPS' if s==1 else 'SPQIJN'):
  w=defaultdict(complex)
  for (x,e),a in v.items():
   for y,b in m.terms(x,op,s,.5):
    mark=0
    if op==('J' if s>0 else 'I'):
     mark=sum(bool(z&5 and z&10) and z!=(12 if s>0 else 3)for _,z in x)
    if op==('I' if s>0 else 'J'):
     mark=sum(z==(12 if s>0 else 3)for _,z in y)
    w[y,(e+mark*record)%3]+=a*b
  v=w
 return v
def compare(s,t):
 m.r=law.Ring('906')
 v={(m.r.start,0):1}
 for _ in range(t-1):v=advance(v,s,0)
 plain=advance(v,s,0)
 marked=advance(v,s,1)
 undo=advance(advance(marked,-s,-1),s,0)
 uniform=advance({(x,e):a/sqrt(3) for (x,j),a in v.items()for e in range(3)},s,1)
 for name,z in [('baseline',plain),('record',marked),('uncompute',undo),('uniform',uniform)]:
  for k in range(t,12):z=advance(z,s,0)
  assert abs(sum(abs(b)**2 for b in z.values())-1)<1.e-12
  p=sum(abs(b)**2 for (x,j),b in z.items()if len(x)==4)
  if name=='baseline':
   ref=p
   assert abs(ref-({1:.062067616,-1:.049148750}[s]))<5.e-10
  if name=='record':
   assert abs(p-({1:.063115439,-1:.048220497}[s]))<5.e-10
  else:assert abs(p-ref)<1.e-12
  print(s*12,s*t,name,'%.12f'%p,'%+.12f'%(p-ref))
for s,t in [(-1,4),(1,6)]:compare(s,t)

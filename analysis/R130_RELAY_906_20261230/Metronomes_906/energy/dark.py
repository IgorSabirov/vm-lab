"""Named dark cycle. Run from this directory, python3 -B dark.py.
All nonzero amplitudes are dyadic Gaussian rationals; no floating trig terms."""
import sys
from collections import defaultdict
from fractions import Fraction
from itertools import product
import second as m
import law
r=m.r=law.Ring('906')
names0=tuple(i for i,_ in r.start)
names1=tuple(r.join(r.half(i,1),r.half((i+1)%3,0))for i in names0)
def state(index):
 k=index%6
 words=[('B60','970'),('1E2','1D2'),('4A3','583'),('60B','709'),('21E','21D'),('A34','835')][k]
 phase=[(1,0),(0,1),(0,1),(-1,0),(0,-1),(0,-1)][k]
 return {tuple((u,int(a,16))for u,a in zip(names0 if k%2 else names1,w)):tuple(z*b for b in phase)for z,w in zip((1,-1),words)}
def gates(x,op,s):
 if op=='N':
  assert m.R(x)==5
  yield x,(1,0)
 elif op=='J':
  y=m.I(x)
  assert abs(len(x)-len(y))!=1 or m.R(y)>5
  yield x,(1,0)
 elif op=='P':
  idx=m.toggles(x)
  for flags in product((1,-1),repeat=len(idx)):
   y=x;t=(1,0)
   for j,b in zip(idx,flags):
    if b==-1:y=m.toggle(y,j)
    t=law.mul(t,(Fraction(1,2),Fraction(s*b,2)))
   yield y,t
 else:
  for y,z in m.terms(x,op,s,None):
   assert z==1
   yield y,(1,0)
for s in (1,-1):
 v=state(0)
 for k in range(6):
  for op in ('NJIQPS' if s==1 else 'SPQIJN'):
   nxt=defaultdict(lambda:(0,0))
   for x,a in v.items():
    for y,b in gates(x,op,s):nxt[y]=law.add(nxt[y],law.mul(a,b))
   v={x:a for x,a in nxt.items()if a!=(0,0)}
  assert v==state(s*(k+1))
  assert all(len(x)==3 and m.R(x)==5 for x in v)
  print(s*(k+1),[(law.word(x),a)for x,a in v.items()])
print('Exact dark cycle verified in both directions')
from relations import relation
for k in range(6):
 vals=[relation(tuple(m for _,m in x)) for x in state(k)]
 assert vals[0][2]==vals[1][2]
 print(k,'F, R, F+R, F-R',vals)

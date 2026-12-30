"""Single-shot counter observations made on distinct copies of K_E_906.
Run python3 -B clock.py with assertions. Local cert.py and dark.py are unmodified.
The extra lower-bound certificates use the same dyadic gate/error controls as cert.py.
"""
from fractions import Fraction as Fr
from collections import defaultdict
import contextlib,io
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import second as m,law
with contextlib.redirect_stdout(io.StringIO()):import dark

def before(op,s,x):
 if op!=('J' if s>0 else 'I'):return 0
 return sum(bool(z&5 and z&10) and z!=(12 if s>0 else 3)for _,z in x)

def after(op,s,y):
 if op!=('I' if s>0 else 'J'):return 0
 return sum(z==(12 if s>0 else 3)for _,z in y)

def ops(s):return 'NJIQPS' if s==1 else 'SPQIJN'

def dark_test():
 for s in (1,-1):
  v=dark.state(0)
  for k in range(6):
   w={(x,0):a for x,a in v.items()}
   for op in ops(s):
    nxt=defaultdict(lambda:(0,0))
    for (x,t),a in w.items():
     for y,b in dark.gates(x,op,s):
      p=t+before(op,s,x)+after(op,s,y)
      assert 0<=p<=2
      nxt[y,p]=law.add(nxt[y,p],law.mul(a,b))
    w={x:a for x,a in nxt.items()if a!=(0,0)}
   tick=((2,1,1)if s>0 else (1,1,2))[k%3]
   v=dark.state(s*(k+1))
   assert w=={(y,tick):a for y,a in v.items()}
   print('dark',s,k+1,[(law.word(x),t)for (x,t),a in w.items()])
dark_test()

# This import also recertifies the original rank bounds in K_E.
with contextlib.redirect_stdout(io.StringIO()):import cert as c
assert tuple(dark.state(0))==tuple(c.basis[2:4])
for case in [('P',9,26),('NF',10,36),('F',17,36)]:
 c.certify(*case)

def marked(v,s):
 v={(x,0):row for x,row in v.items()}
 for op in ops(s):
  nxt={}
  for (x,e),row in v.items():
   for y,b in c.gate(x,op,s):
    key=y,e+before(op,s,x)+after(op,s,y)
    assert 0<=key[1]<=2
    if key not in nxt:nxt[key]=[(0,0)]*6
    nxt[key]=[law.add(a,law.mul(z,b))for a,z in zip(nxt[key],row)]
  v=nxt
 return v

Q,H=c.Q,c.H
scale=4*Q**2 # scale for one NJIQPS or SPQIJN step
def back(x):return (x+scale//2)//scale
for s in (1,-1):
 v={x:[(u*Q,z*Q)for u,z in a]for x,a in c.start.items()}
 delta=Fr(0)
 for k in range(1,11):
  w=marked(v,s)
  by_e=[[0]*36 for i in range(3)]
  unrecorded={}
  for (x,e),row in w.items():
   by_e[e]=[a+b for a,b in zip(by_e[e],c.coeff(row))]
   if x not in unrecorded:unrecorded[x]=[(0,0)]*6
   unrecorded[x]=[law.add(a,b)for a,b in zip(unrecorded[x],row)]
  # K_e columns are evaluated BEFORE rounding onto the working grid.
  delta=c.tangent*delta+c.tangent-1
  assert 16*(2*delta+delta**2)<Fr(1,2*H)
  for e,vec in enumerate(by_e):
   c.effects[s*k,'E'+str(e)]=[round(Fr(h*H,(Q*scale)**2))for h in vec]
  assert len(unrecorded)<=30000
  v={x:[(back(u),back(z))for u,z in a]for x,a in unrecorded.items()}
  delta+=Fr(245,Q)
for case in [('E',10,26),('NE',8,26),('EF',9,36)]:
 c.certify(*case)

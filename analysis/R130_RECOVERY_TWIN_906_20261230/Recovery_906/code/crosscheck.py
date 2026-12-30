"""Independent mask-only implementation: no dense, port, induct, or twins import."""
from pathlib import Path
import csv, sys, json
from itertools import product
from collections import Counter
root=Path(sys.argv[1])
A=[0,1,4,5]
B=[0,2,8,10]
def rotate(s):return s[1:]+s[:1]
def equiv(s,t):return len(s)==len(t) and s in t+t
def stepI(z):
 if z[-1:]+z[:1] in [b'12',b'84']:z=rotate(z)
 # Change all four exact blocks simultaneously by temporarily using symbols outside hex.
 return z.replace(b'12',b'X').replace(b'84',b'Y').replace(b'3',b'12').replace(b'C',b'84').replace(b'X',b'3').replace(b'Y',b'C')
def tab(forward,coupling):
 R={}
 for l,r in product(range(16),repeat=2):
  a,b=A.index(r&5),B.index(l&10)
  if forward:
   P=(0,2,3,1) if coupling and a*b else (0,2,1,3)
   a,b=P[a],P[b]
  else:
   a=((0,3,1,2) if coupling and r&10 else (0,2,1,3))[a]
   b=((0,3,1,2) if coupling and l&5 else (0,2,1,3))[b]
  R[ord('%X'%l),ord('%X'%r)]=ord('%X'%(A[a]+B[b]))
 return R
lut={(s,c):tab(s==1,c) for s,c in product([1,-1],[True,False])}
def step(z,s,c=True):
 r=lut[s,c]
 if s==1:
  y=stepI(z);return bytes(map(r.__getitem__,zip(y,rotate(y))))
 return stepI(bytes(map(r.__getitem__,zip(rotate(z),z))))
# Derive the projection independently, including the high bits.
geo=bytes.maketrans(b'0123456789ABCDEF',bytes(48+int(bool(m&5))+2*bool(m&10)for m in range(16)))
def proj(z):return z.translate(geo)
def mult(z):return sorted(z)
# Rebuild the preimage list from the four-state rules. Check every single
# element, including rotations. Check the geometry for all direct rays.
words=[x.encode()for x in json.loads((root/'twins.json').read_text())['inputs']]
ref=set(r['word'].encode()for r in csv.DictReader((root/'preimages.csv').open()))
pre=set()
for data in product(['1'+x+y+'7B'for x in '15'for y in '145'],repeat=3):
 z=''.join(data).encode()
 for _ in range(6):z=step(z,-1)
 if mult(z)==mult(words[0]):
  for _ in z:pre.add(z);z=rotate(z)
assert ref==pre and len(pre)==88
n=0
with (root/'trajectories.csv').open() as f:
 for r in csv.DictReader(f):
  if int(r['t'])==0:states=words;s=int(r['sign']);c=r['law']=='G'
  assert [len(w)for w in states]==[int(r[k])for k in ('A','Ax','B','Bx')]
  for i,k in [(0,'geomA'),(2,'geomB')]:
   assert equiv(proj(states[i]),proj(states[i+1]))==bool(int(r[k]))
   assert not equiv(states[i],states[i+1])
  states=[step(w,s,c)for w in states];n+=1
assert n==9220
# A and B pre-kick words have identical empirical k-gram entropy for k=1..22.
with (root/'entropy.csv').open('w') as f:
 t=csv.writer(f,lineterminator='\n');t.writerow(['k','counts_A','counts_B','equal'])
 for k in range(1,23):
  x,y=[sorted(Counter((w+w)[j:j+k] for j in range(22)).values()) for w in words[::2]]
  assert x==y;t.writerow([k,' '.join(map(str,x)),' '.join(map(str,y)),1])
print('independent geometry, length and distinct colours confirmed on',n,'times x 4 trajectories; all 88 preimages')

from itertools import product
from collections import defaultdict
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import dense as d
d.law='G'
def occ(w):return ''.join(str(int(bool(m&5))+2*bool(m&10)) for m,a,b in w)
def count(w):return sum(int((m&5)==5)+int((m&10)==10)for m,a,b in w)
def period(w):
 z=d.parse(w);Z=z
 C=[]
 for i in range(1,41):
  a,z=d.step(z,1)
  if len(z)>len(w)+2:return None
  C.append((occ(a),count(a),sum(m==7 for m,u,v in a),sum(u!=None and v!=None and m!=12 for m,u,v in a)+sum((m,a[(j+1)%len(a)][0])==(8,4) for j,(m,u,v) in enumerate(a))))
  if z==Z:return tuple(C)
for n in range(3,8):
 generic={}
 for rest in product('0123',repeat=n-3):
  occ0='120'+''.join(rest)
  l=occ0+occ0[:2]
  if sum(l[i:i+3] in ('120','210')for i in range(n))!=1:continue
  for mask in product(*['0' if c=='0'else '145'if c=='1' else '28A'if c=='2'else '3679BCDEF'for c in occ0]):
   w=''.join(mask)
   p=period(w)
   if not p:continue
   q=period(w[1]+w[0]+w[2:])
   if not q:continue
   for case,st in enumerate((lambda s:s, lambda s:tuple((b,c,e)for b,c,d,e in s),lambda s:tuple((b,e) for b,c,d,e in s))):
    key=(case,st(p),st(q),''.join(sorted(w)))
    if key in generic:
     print(n,case,generic[key],w,len(p),len(q),flush=True)
     if case<2:exit()
    generic[key]=w
 print(n,len(generic),flush=True)

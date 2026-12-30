"""Uniform mixtures with positive conserved entropy. Same criterion and proof as in local/."""
from common import *
sys.path.append(str(Path('local').resolve()))
import formal
import run as local
def block(t):
 x,y=formal.X,formal.Y
 return ''.join(x if i=='0'else y for i in t)
def one(t):
 j,=[i for i in range(len(t))if t[i-1]+t[(i+1)%len(t)]=='00']
 assert j==0
 ans=(formal.U if t[j]=="0"else formal.V)+block(t[1:])
 z,pos=local.kick(local.seeded(t),len(t))
 assert word(z)==ans and pos==8
 return ans
def choose():
 for n in range(5,13):
  L={}
  for p in itertools.product('01', repeat=n):
   w=''.join(p);r=[i for i in range(n)if w[i-1]+w[(i+1)%n]=='00']
   if r!=[0]:continue
   K=tuple(tuple(H(w,i)[0])for i in range(1,n))
   L.setdefault((w.count('0'),K),[[],[]])[int(w[0])].append(w)
  for u,v in L.values():
   if min(len(u),len(v))>=2:return u[:2]+v[:2]
def family(w):
 if len(w)%8:return False
 return any(all(rot(w,i)[j:j+8]in formal.forward for j in range(0,len(w),8))for i in range(8))
def main():
 C=choose();assert len(C)==4 and len(C[0])==12
 assert len(set(canon(t)for t in C))==4
 base=list(map(block,C));hit=list(map(one,C))
 print(C)
 for w in [base,hit]:
  assert len(set(canon(b)for b in w))==4
  for b in w:
   assert sum(a!=None for m,a,c in d.parse(b))==72 and sum(c!=None for m,a,c in d.parse(b))==24
 for k in range(1,145):
  assert len({tuple(H(w,k)[0])for w in base})==1
 assert len(set(''.join(sorted(b)) for b in base))==1
 assert len(set(tuple(H(w,1)[0])for w in hit))==1
 rows=[]
 for i,(b,h)in enumerate(zip(base,hit)):
  z,u=map(d.parse,(b,h))
  for t in range(7):
   ok=lab(z)==lab(u)
   short=canon(geom(z))==canon(geom(u))
   rows.append((i,C[i],t,word(z),word(u),len(z),len(u),int(short),int(ok)))
   assert not t or i<2 or not short
   if t<3:assert not short
   if i<2 and t>=3:assert short and ok
   if t==6:
    assert family(word(z))
    assert (i<2)==family(word(u))
    if i>=2:assert len(u)==95
   z,u=map(lambda x:move(x,1),(z,u))
 table('ensemble','id binary t initial_orbit after_kick n n_hit match_Gamma match_positions',rows)
if __name__=='__main__':main()

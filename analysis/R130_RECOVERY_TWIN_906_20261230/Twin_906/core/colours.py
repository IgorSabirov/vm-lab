"""Extension to the additional Boolean indicators after the kick."""
from common import *
sys.path.append(str(Path('local').resolve()))
import formal,run as local
def q(z):
 _,x,c=z
 return {pair for pair in [(1,3),(3,1)] if any(x[i]==x[j] and (c[i],c[j])==pair for i in range(6)for j in (6,7))}
def short():
 x=local.seeded('001110');y=local.seeded('101100')
 u=local.pulse(x)[0];v=local.pulse(y)[0]
 assert next(k for k in range(1,len(u)+1)if H(word(u),k)[0]!=H(word(v),k)[0])==11
 print('H1',H(word(x),1)[1],H(word(u),1)[1])
 rows=[]
 for j in range(1025):
  T,E,Y2,E02,b,c=local.observe(x)
  L,M,Z2,F02,d1,d2=local.observe(u)
  if j>=3:
   assert (T,E,Y2,E02,bool(b),bool(c))==(L,M,Z2,F02,bool(d1),bool(d2))
   diffs=[(i,l)for i,l in zip(anchor(x),anchor(u))if i!=l]
   assert len(diffs)==1 and all(r[1]==5 for r in diffs[0])
  rows.append((j,b,c,d1,d2,Y2,Z2,E02,F02))
  x,u=move(x,1),move(u,1)
 table('return_colour','t q13 q31 q13_DX q31_DX Y2 Y2_DX E02 E02_DX',rows)
def check():
 P=[a.start(w,1)[1]for w in formal.forward]
 res=[];t=6
 for j in range(48):
  if j==32:
   assert t==39
   w=formal.proof(1)
   P=[(a.Aff(n,w['growth']),tuple(a.Aff(i,r)for i,r in zip(x,w['dx'])),c)for n,x,c in P]
  assert all(z[:2]==P[0][:2] and z[2][6:]==P[0][2][6:]for z in P)
  n,x,c=P[0]
  if x[1]in x[6:]:assert c[1]==2
  masks=list(map(q,P))
  assert masks[0]<=masks[1]|masks[3]
  res.append([j,'affine'if j>=32 else 'prefix',t,*[' '.join(''.join(map(str,p))for p in sorted(m))or '-' for m in masks]])
  z=[a.tick(v,6,1) for v in P]
  assert all(v[0]==z[0][0]for v in z)
  delta=z[0][0]
  if type(delta)==a.Aff or delta>1:assert not any(masks)
  t+=delta.a if type(delta)==a.Aff else delta
  P=[v[1] for v in z]
 table('boolean','j phase t_at_k0 U X extra Y',res)
 assert t==59
if __name__=='__main__':short();check()

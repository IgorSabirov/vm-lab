"""Exact, independent transition implementation; no interning of vertex names."""
from pathlib import Path
from fractions import Fraction as F
import sys,json
sys.path.insert(0,'engine')
import internal as u
r=u.r
if not __debug__: raise RuntimeError()
def has(z):
 return any(m in (3,12)or(m,z[i-1][1]) in ((2,1),(4,8))for i,(_,m)in enumerate(z))
def cross(p,q):
 a=b=0
 for z in p.keys()&q.keys():
  x,y=p[z];v,w=q[z]
  a+=x*v+y*w;b+=x*w-y*v
 return a,b
def check(law,short=False,inv=False,h=133):
 if short:start=['BC','EC','FC']
 else:
  start=['A'+'0'*20+'8'+'0'*5+'4'+'0'*11+c+'0'*14 for c in '145']
  assert all(len(x)==54 for x in start)
 expected=None if short else json.load(open('data/'+law+('_c_big' if law=='joint' else '_c')+'.json'))['backward' if inv else 'forward']
 V=[{r.initial(w):r.ONE}for w in start];result=[]
 for t in range(h+1):
  den=256**t
  assert all(sum(map(r.abs2,v.values()))==den for v in V)
  subset=[{z:x for z,x in v.items()if has(z)}for v in V]
  prob=[sum(map(r.abs2,v.values())) for v in subset]
  row=[prob[k]-prob[2] for k in (0,1)]+[2*f for i,j in ((0,1),(0,2),(1,2))for f in cross(subset[i],subset[j])]
  terms=[str(F(x,den)) for x in row]if any(row)else []
  if expected is not None:assert expected[t][-1]==terms,(law,t)
  result.append([(-1 if inv else 1)*t,str(F(prob[2],den)),terms or ['0']*8])
  if t<h:V=[u.step(v,law,True,inv,False,2) for v in V]
 return result
if __name__=='__main__':
 law=sys.argv[1];short=(law=='short')
 for inverse in [False,True]:
  z=check('joint'if short else law,short,inverse,10 if short else (133 if law=='joint'else 76))
  print(json.dumps(z),flush=True)

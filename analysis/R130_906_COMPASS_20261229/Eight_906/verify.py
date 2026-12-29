from rank import *
from itertools import product
import csv
if not __debug__:raise RuntimeError
def pairwise(a,b):
 return [z for p in zip(a,b) for z in p]
for law in ('joint','minus','plus','short'):
 a,b=[json.loads(line)for line in open('data/second_'+law+'.jsonl')]
 if law=='short':
  rr={int(row[0]):row[1:]for row in list(csv.reader(open('small/data/effect.csv')))[1:]}
  for t,k,v in a+b: assert rr[t]==v+[k]
 for name,rows in [('forward',a),('backward',b),('both',pairwise(a,b))]:
  t=cert(rows);print(law,name,t)
  if law=='joint' and name=='forward':
   assert t['det']=='9/562949953421312'
   assert cert(a[:112])['rank']==4 and cert(a[:133])['rank']==7 and cert(a)['rank']==8
   assert [i for i in range(8) if all(s.Rational(y[2][i])==0 for y in a[:112])]==[2,4,6,7]
  if law in ('plus','minus') and name=='both':assert t['det']=='45/137438953472'
 if law=='short':continue
 def get(key):return json.load(open(f'data/{law}_{key}.json'))
 d=get('all')
 for side in ('forward','backward'):
  assert all(z[2]==0 and all(q=='0'for q in z[-1][26:])for z in d[side])
  for v in 'ijk':
   assert all(z[2]==0 and all(q=='0'for q in z[-1][2:])for z in get(v)[side])
   assert get(v)[side][-1][1]==2
 p=pairwise(d['forward'],d['backward'])
 tmp=lambda v: [[y[0],y[-1][:26]]for y in v]
 assert [cert(tmp(v))['rank'] for v in (d['forward'],d['backward'],p)]==[14,17 if law=='joint' else 21,26]
 assert cert(tmp(p))['times']==d['both']
 print(law,'placement diagonal rank',d['forward'][-1][1],d['backward'][-1][1],len(d['both']))
# coordinates of a qutrit in |00>,|01>,|10>. Each marginal retains a 2x2 matrix.
q=s.symbols('q0:8',real=True)
x,y,a,b,c,d,e,f=q
rho=s.Matrix([[x,a+b*s.I,c+d*s.I,0],[a-b*s.I,y,e+f*s.I,0],[c-d*s.I,e-f*s.I,1-x-y,0],[0,0,0,0]])
def parts(m):return [z for e in m for z in e.as_real_imag()]
u=s.Matrix(2,2,lambda i,j:sum(rho[2*i+k,2*j+k] for k in range(2)))
v=s.Matrix(2,2,lambda i,j:sum(rho[i+2*k,j+2*k] for k in range(2)))
partial=s.Matrix(parts(u)+parts(v)).jacobian(q)
assert partial.rank()==6 and partial[:,6:]==s.zeros(16,2)
assert s.Matrix(parts(rho)).jacobian(q).rank()==8
print('Qutrit in two qubits, individual marginals 6, joint 8.')

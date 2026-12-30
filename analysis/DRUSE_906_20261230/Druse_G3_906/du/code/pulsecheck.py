"""Paired control matched to V0-. Free evolution from the exact same G1 aggregate
with or without the tensile pulse. The probe frame follows the same old material.
The pulse case must reproduce the archived break before the comparison is made.
"""
from seam import *
folder=Path('data/pulse')
def compare():
 folder.mkdir(exist_ok=True)
 t='p0m_vac'
 x0,v0,x,v,n=loaded(t);pid=np.load(path/(t+'-ids.npz'));I=pid['pid']
 X=x[I];V=v[I]
 reference=np.load(path/(t+'-break.npz'))
 for name,vel in [('with',V+pid['dv']),('without',V)]:
  m=MD(X,vel,.004)
  xx=[X];vv=[vel]
  for j in range(40):
   m.run(60);xx.append(m.get('x'));vv.append(m.get('v'))
  m.close()
  np.savez(folder/(name+'.npz'),x=xx,v=vv)
  if name=='with':
   print('match',np.max(np.abs(np.array(xx)[reference['j']]-reference['x'])),flush=True)
   assert np.array_equal(np.array(xx)[reference['j']],reference['x'])
def evaluate():
 t='p0m_vac'
 x0,v0,x,v,n=loaded(t);pid=np.load(path/(t+'-ids.npz'));I=pid['pid']
 X=x[I];U=base(0);A=fit(x0[:n],x[:n]);c=x[:n].mean(0)-x0[:n].mean(0)@A
 out=[]
 for name in ['with','without']:
  z=np.load(folder/(name+'.npz'))
  for j,y in enumerate(z['x']):
   ix=pid['i1']
   B=fit(X[ix],y[ix]);d=y[ix].mean(0)-X[ix].mean(0)@B
   calls=section(y,0,np.arange(len(y)),A@B,c@B+d,U)
   for row in calls:
    hits=list(map(int,row['new_ids'].split()))
    out.append(dict(protocol=name,time=round(j*.24,3),plane=row['plane'],sided=len(hits),cluster=row['cluster'],onB=sum(np.isin(hits,ix)),seed=sum(I[hits]<n),firstgas=sum(I[hits]>=n),ids=' '.join(map(str,I[hits]))))
 write('pulse.csv',out)
if __name__=='__main__':
 if len(sys.argv)==1:compare()
 evaluate()

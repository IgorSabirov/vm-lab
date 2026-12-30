"""Time-resolved plane test on the V0- trajectory, old and new matter.
The same plane and tolerance are used at every sampled time. The positions are instantaneous.
No claim that the first positive frame dates the formation of a stable defect."""
from seam import *
def runv():
 t='p0m_vac'
 V=np.load(path/(t+'.npz'));S=np.load(path/(t+'-ids.npz'));Z=np.load(path/(t+'-break.npz'));pid=S['pid']
 x0=V['x'][0];n=int(V['old']);U=base(0)
 x=V['x'][-1];A=fit(x0[:n],x[:n]);c=x[:n].mean(0)-x0[:n].mean(0)@A
 arr=[]
 def inspect0(stage,j,y,ids,M,center,orig):
  calls=section(y,0,ids,M,center,U)[0]
  hits=list(map(int,calls['new_ids'].split()))
  arr.append(dict(stage=stage,time=round(j*.24,3),n=len(ids),sided=len(hits),cluster=calls['cluster'],seed=sum(orig[hits]<n),firstgas=sum(orig[hits]>=n),ids=' '.join(map(str,orig[hits]))))
 for j,y in zip(V['j'],V['x']):
  a=fit(x0[:n],y[:n]);b=y[:n].mean(0)-x0[:n].mean(0)@a
  inspect0('G1',j,y,comps(y)[0],a,b,np.arange(len(y)))
 for r in (0,1):
  ix=S['i'+str(r)];q=x[pid[ix]]
  for j,y in zip(Z['j'],Z['x']):
   a=fit(q,y[ix]);b=y[ix].mean(0)-q.mean(0)@a
   inspect0('break'+str(r),j,y,np.arange(len(y)),A@a,c@a+b,pid)
   inspect0('piece'+str(r),j,y,ix,A@a,c@a+b,pid)
 write('emerge.csv',arr)
if __name__=='__main__':runv()

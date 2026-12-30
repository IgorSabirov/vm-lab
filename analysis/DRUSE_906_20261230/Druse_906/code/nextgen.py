from grow import *
from itertools import product
from concurrent.futures import ThreadPoolExecutor
import subprocess
R=Rotation.from_rotvec(np.array([1.,2.,-1.])*np.deg2rad(39)/np.sqrt(6)).as_matrix()
def cut(k,s,f,r):
 tag=f'p{k}{s}_{f}'
 d=np.load(path/(tag+'-break.npz'));ix=np.load(path/(tag+'-ids.npz'))['i'+str(r)]
 return dz(d['x'][-1,ix]),dz(d['v'][-1,ix])
def fresh(k,r):
 # One fresh, isotropic feed shared by twin, reference, both time preparations and the rotation test.
 cores=[cut(k,s,f,r)[0] for s,f in product('pm',['twin','vac'])]
 c=np.vstack(cores);tree=cKDTree(np.vstack([c,c@R.T]))
 rng=np.random.default_rng(72100+k*2+r)
 xyz=rng.uniform(-12.,12.,(40000,3))
 rad=np.linalg.norm(xyz,axis=1);xyz=xyz[(rad<12.)&(rad>5.8)]
 xyz=xyz[tree.query(xyz)[0]>1.14]
 ids=[];good=np.ones(len(xyz),bool);nb=cKDTree(xyz).query_ball_tree(cKDTree(xyz),1.04)
 for j in range(len(xyz)):
  if good[j]:
   ids.append(j);good[nb[j]]=False
   if len(ids)==1250:break
 assert len(ids)==1250
 gas=xyz[ids];vv=vtemp(gas,rng.normal(size=gas.shape),.25)
 np.savez(path/f'gas{k}_{r}.npz',x=gas,v=vv)
def gen2(k,s,f,r,mode):
 tag=f'd{k}{s}_{f}_{r}_{mode}'
 x,v=cut(k,s,f,r)
 if mode=='rot':x=x@R.T;v=v@R.T
 if mode=='shuffle':v=np.random.default_rng(6500+10*k+r).permutation(v)
 if mode=='empty':x=x[:0];v=v[:0]
 n=len(x);g=np.load(path/f'gas{k}_{r}.npz')
 x=np.vstack([x,g['x']]);v=np.vstack([v,g['v']*(1 if s=='p' else -1)])
 assert cKDTree(x).query(x,2)[0][:,1].min()>.83
 x,v=run(tag,x,v,n,dt=.004,stages=((250,.222,.62),(25,.055,.6)))
 cc=comps(x);p=cc[0]
 print(tag,snap(x,v,p),sum(p<n),len(cc),flush=True)
def invoke(z):
 k,s,f,r,mode=z
 with open(f'logs/d{k}{s}_{f}_{r}_{mode}.log','w') as log:
  return subprocess.call([sys.executable,__file__,str(k),s,f,str(r),mode],stdout=log,stderr=log)
if __name__=='__main__':
 if len(sys.argv)>1:
  k,s,f,r,mode=sys.argv[1:];gen2(int(k),s,f,int(r),mode)
 else:
  for k,r in product(range(4),range(2)):fresh(k,r)
  jobs=[(k,s,f,r,m)for m in ['raw','rot','shuffle','empty']for f in ['twin','vac']if f=='twin' or m!='empty' for k,s,r in product(range(4),'pm',range(2))]
  with ThreadPoolExecutor(7) as pool:
   c=list(pool.map(invoke,jobs))
  failed=[q for q,y in zip(jobs,c) if y]
  if failed:raise RuntimeError(f"Failed second-growth tasks: {failed}")
  print("Completed",len(jobs),"second-growth tasks")

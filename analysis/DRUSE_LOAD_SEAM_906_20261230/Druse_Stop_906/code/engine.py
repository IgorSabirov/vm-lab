import os
for key,value in dict(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',UCX_TLS='self',HWLOC_COMPONENTS='-linux,stop',HWLOC_SYNTHETIC='core:1 pu:1').items():os.environ.setdefault(key,value)
import numpy as np,ctypes as ct, time
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial.transform import Rotation
from lammps import lammps
def comps(x,cut=1.48):
 i,j=cKDTree(x).query_pairs(cut,output_type='ndarray').T
 n,c=connected_components(coo_matrix((np.ones(len(i)),(i,j)),shape=(len(x),len(x))),directed=False)
 return [np.where(c==k)[0] for k in np.argsort(-np.bincount(c),kind='stable')]
def dz(x):return x-x.mean(0)
def orient(x):return x.T@x/len(x)
def T(v):return np.sum(dz(v)**2)/(3*len(v)-3)
def vtemp(x,v,t):
 x=dz(x);v=dz(v)
 I=x.T@x; w=np.linalg.solve(np.trace(I)*np.eye(3)-I,np.cross(x,v).sum(axis=0))
 v=v-np.cross(w,x)
 return v*np.sqrt(t/T(v))
def seed(defect=1,r=3.7):
 x=np.stack(np.meshgrid(*([np.arange(-7,8)]*3)),axis=-1).reshape(-1,3)
 x=x[(x.sum(1)%2==0)&(np.linalg.norm(x,axis=1)*.775<r)]
 if defect: x=x[~np.any(np.all(x[:,None,:]==np.array([[0,0,0],[2,1,1],[-1,-1,2]])[None,:,:],axis=-1),axis=1)]
 return dz(x*.775)
def cloud(rng,rin,n,rho=.2,gap=1.04):
 rout=(rin**3+3*n/(4*np.pi*rho))**(1/3)
 bins=set();pos=[]; grid={};deltas=np.indices((3,3,3)).reshape(3,-1).T-1
 for i in range(20):
  x=rng.uniform(-rout,rout,(max(n*6,200),3));rad=np.linalg.norm(x,axis=1);x=x[(rad>rin)&(rad<rout)]
  if len(pos):x=x[cKDTree(pos).query(x)[0]>gap]
  use=np.ones(len(x),bool)
  if not len(x):continue
  nb=cKDTree(x).query_ball_tree(cKDTree(x),gap)
  for k in range(len(x)):
   if use[k]:pos.append(x[k]);use[nb[k]]=False
   if len(pos)==n:return np.array(pos)
 raise ValueError(len(pos))
class MD:
 def __init__(self,x,v,dt=.004,cell=0.):
  self.n=len(x);self.dt=dt
  l=self.l=lammps(cmdargs=['-screen','none','-log','none','-nocite'])
  box=np.abs(x).max()+4
  if cell:box=cell/2
  bound='p p p' if cell else 's s s'
  neigh='0.35 bin' if cell else '0.55 nsq'
  l.commands_string(f"""units lj
atom_style atomic
atom_modify map array sort 0 0.0
boundary {bound}
region cell block -{box} {box} -{box} {box} -{box} {box} units box
create_box 1 cell
mass 1 1
pair_style lj/smooth/linear 2.3
pair_coeff 1 1 1.0 1.0 2.3
neighbor {neigh}
neigh_modify every 1 delay 0 check yes
timestep {dt}
thermo 1000000
thermo_style custom step ke pe etotal temp
thermo_modify norm no lost error
fix integrate all nve""")
  l.create_atoms(len(x),list(range(1,len(x)+1)),[1]*len(x),np.ascontiguousarray(x,dtype='d').ravel(),np.ascontiguousarray(v,dtype='d').ravel())
  l.command("run 0 post no")
  assert l.get_natoms()==self.n
 def run(self,n):self.l.command(f'run {n} pre no post no')
 def get(self,s):return np.ctypeslib.as_array(self.l.gather_atoms(s,1,3)).copy().reshape(-1,3)
 def set(self,s,w):
  a=np.ascontiguousarray(w,dtype='d')
  self.l.scatter_atoms(s,1,3,a.ctypes.data_as(ct.POINTER(ct.c_double)))
 def E(self):return self.l.get_thermo('etotal')
 def close(self):self.l.close()
def prep(x,number,rs=90600,rho=.2,t=.25,gap=1.13,ri=None):
 rng=np.random.default_rng(rs)
 if ri is None:ri=np.linalg.norm(x,axis=1).max()+gap
 gas=cloud(rng,ri,number,rho)
 xx=np.vstack([x,gas]);v=vtemp(xx,rng.normal(size=xx.shape),t)
 return xx,v
def q6(x):
 from scipy.special import sph_harm_y
 i,j=cKDTree(x).query_pairs(1.415,output_type='ndarray').T
 r=x[i]-x[j];r/=np.linalg.norm(r,axis=1)[:,None]
 y=sph_harm_y(6,np.arange(-6,7)[None,:],np.arccos(r[:,2:3]),np.arctan2(r[:,1:2],r[:,0:1]))
 Q=np.zeros((len(x),13),complex);np.add.at(Q,i,y); np.add.at(Q,j,y)
 unit=Q/np.maximum(1e-12,np.linalg.norm(Q,axis=1)[:,None])
 good=np.real((unit[i]*unit[j].conj()).sum(axis=1))>.65
 count=np.bincount(np.r_[i[good],j[good]],minlength=len(x))
 return Q,count

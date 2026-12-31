"""Counterfactual pair. Invert the surviving G4 atoms about their centroid in a common G5 bath."""
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
import sys
P=Path(__file__).resolve().parent
def centered(x):return x-x.mean(0)
def vtemp(x,v,t):
 x=centered(x);v=centered(v)
 I=x.T@x; w=np.linalg.solve(np.trace(I)*np.eye(3)-I,np.cross(x,v).sum(axis=0))
 v=v-np.cross(w,x)
 return v*np.sqrt(t*(3*len(v)-3)/np.sum(v*v))
def bath(x,tag):
 rs=90631000+int(tag[0])*1000+(500 if tag[1]=='p' else 0)+int(tag[2:])
 rng=np.random.default_rng(rs)
 n=1672-len(x);z=rng.uniform(-10.5,10.5,(30000,3))
 z=z[np.linalg.norm(z,axis=1)<10.5];z=z[cKDTree(np.vstack([x,-x])).query(z)[0]>1.14]
 nb=cKDTree(z).query_ball_tree(cKDTree(z),1.04)
 good=np.ones(len(z),bool);ids=[]
 for j in range(len(z)):
    if good[j]:
        ids.append(j);good[nb[j]]=False
        if len(ids)==n:break
 assert len(ids)==n,(tag,len(ids),n)
 g=z[ids];w=rng.normal(size=g.shape)
 return g,vtemp(g,w,.25),rs
def initial(p):
 z=np.load(p);m=len(z['x']);x=centered(z['y'][m:]);v=centered(z['v'][m:])
 g,w,rs=bath(x,p.stem)
 return m,x,v,g,w,rs
if __name__=='__main__':
 import md
 out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
 dt=float(sys.argv[2])
 for p in sorted((P/'in').glob('*.npz')):
    if 'v' not in np.load(p):continue
    tag=p.stem
    if len(sys.argv)>3 and tag not in sys.argv[3:]:continue
    m,x,v,g,w,rs=initial(p)
    for s in (1,-1):
        print(dt,tag,s,flush=True)
        X,V,th=md.run(np.vstack((s*x,g)),np.vstack((s*v,w)),dt=dt,blocks=275,save=25,warm=250,alpha=.62,temp=.222)
        np.savez(out/f'{tag}_{s}_{dt}.npz',X=X,V=V,th=th,seed=rs,old=m)

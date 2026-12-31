import numpy as np
from pathlib import Path
from detect import look
from scipy.spatial import cKDTree
from start import energy
import sys,csv
def read(tag):
    return np.load(Path('archive')/(tag+'_G1.npz'))['x']
def extract(x,rad=2.65):
    k,O,tr,N,e,ids,ns=look(x)
    out=[]
    for i,n in zip(ids,ns):
        a=x[ids]-x[i]
        use=(np.abs(a@n)<.4)&(np.abs(ns@n)>.97)&(np.linalg.norm(a,axis=1)<rad)
        if sum(use)<3:continue
        sub=a[use];rw=np.linalg.svd(sub-sub.mean(0))[2][-1]
        if abs(n@rw)<.985: continue
        n=np.sign(n@rw)*rw
        y=x-x[i]
        ix=np.flatnonzero(np.linalg.norm(y,axis=1)<rad)
        z=y[ix];u=z@n
        if not (min(np.abs(abs(u)-.45))>.10):continue
        a0=z[np.abs(u)<.45]
        ring=a0[(np.linalg.norm(a0,axis=1)<1.35)&(np.linalg.norm(a0,axis=1)>.5)]
        if len(ring)!=6:continue
        z=z-ring.mean(0)
        fixed=z@n
        turning=2*np.outer(fixed,n)-z
        XX=[];mn=[];eng=[]
        for j in range(4):
            mask=((u>.45)&bool(j&1))|((u<-.45)&bool(j&2))
            X=np.where(mask[:,None],turning,z)
            XX.append(X);mn.append(cKDTree(X).query(X,2)[0][:,1].min());eng.append(energy(X))
        if min(mn)<.945:continue
        out.append(((-sum(use),np.ptp(eng),i),dict(x=np.array(XX),n=n,ix=ix,central=i,base=u,energy=eng,dist=mn,rad=rad)))
    if not out:return None
    return min(out,key=lambda a:a[0])[1]
if __name__=='__main__':
 for f in sorted(Path('archive').glob('*.npz')):
    tag=f.name.split('_')[0]
    x=read(tag)
    for r in (2.45,2.65,2.9,3.15,3.4):
        v=extract(x,r)
        if v is None:print(tag,r,'--');continue
        print(tag,r,len(v['ix']),v['central'],'D', [len(look(q)[-2]) for q in v['x']],'F',[sum(look(q)[0]==1) for q in v['x']],np.round(v['energy'],2),np.round(v['dist'],3))

"""Integrate from a single phase-space point. No diagnosis changes the dynamics."""
import numpy as np, sys, time, os
from pathlib import Path
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
ROOT=Path(__file__).resolve().parents[1]
axis=np.array([1.,.2,.1]);axis/=np.linalg.norm(axis)
def init(key,dose=.90):
    with np.load(ROOT/'input'/(key+'.npz'))as f:x=f['x'];v=f['v']
    assert len(x)==1672 and np.ptp(x,axis=0).max()+2.30<64
    u=x-x.mean(0)
    w=np.tanh((u@axis)[:,None]/.65)*axis;w-=w.mean(0)
    a=.5*np.sum(w*w);b=np.sum(w*v)
    A=(np.sqrt(b*b+4*a*len(x)*dose)-b)/(2*a) if dose else 0.
    dv=A*w
    assert abs((np.sum((v+dv)**2)-np.sum(v*v))/(2*len(x))-dose)<1e-12
    return x,v+dv,A
def classify(x,L=0.):
    pos=x%L if L else x
    tree=cKDTree(pos,boxsize=L or None)
    i,j=tree.query_pairs(2.30,output_type='ndarray').T
    d=pos[i]-pos[j]
    if L:d-=L*np.rint(d/L)
    r2=np.einsum('ij,ij->i',d,d)
    def labels(i,j):
        A=coo_matrix((np.ones(len(i),dtype=np.uint8),(i,j)),shape=(len(x),len(x)))
        _,l=connected_components(A,directed=False)
        n=np.bincount(l)
        return (-n).argsort(kind='stable').argsort()[l]
    c=labels(i,j);sel=r2<=1.48**2
    core=labels(i[sel],j[sel])
    return np.array([c,core],dtype=np.int16)
def tags():
    for group in ('free','box'):
        for f in sorted((ROOT/'input').glob('3*.npz')):
            for sign in 'pm':yield group+'_'+f.stem+'_'+sign
    for group in ('free0','box0'):
        for sign in 'pm':yield group+'_3m000_'+sign
def run(tag,dt=.004,dirname='paths'):
    from engine import MD
    start=time.monotonic();group,key,sign=tag.split('_')
    L=64. if group.startswith('box')else 0.
    out=ROOT/dirname/(tag+'.npz');out.parent.mkdir(exist_ok=True)
    if out.is_file():return
    x,v,A=init(key,0. if group.endswith('0')else .90)
    if sign=='m':v=-v
    # A uniform translation puts the initial state in the periodic cube.
    offset=(x.max(0)+x.min(0))/2 if L else np.zeros(3)
    x=x-offset
    m=MD(x,v,dt,cell=L)
    sample=round(.24/dt)
    X=[];V=[];K=[];energy=[];cc=[];cross=[];momentum=[];temp=[]
    old=x.copy();image=np.zeros(x.shape,dtype=np.int64)
    for j in range(641):
        if j:m.run(sample)
        pos=m.get('x');vel=m.get('v')
        if L:
            d=pos-old;inc=-np.rint(d/L).astype(np.int64);image+=inc
            assert np.max(abs(d+inc*L))<L/4
            old=pos
        full=pos+image*L+offset
        cc.append(classify(pos,L))
        cross.append(np.count_nonzero(np.any(image!=0,axis=1)))
        energy.append(m.E()/len(v));momentum.append(vel.sum(0));temp.append(np.mean((vel-vel.mean(0))**2))
        if j%20==0 or j in [1,639]:
            X.append(full);V.append(vel);K.append(j*sample)
    m.close()
    assert len(X)==35
    np.savez_compressed(out.with_suffix('.part.npz'),tag=tag,dt=dt,cell=L,A=A,offset=offset,x=X,v=V,k=K,lab=cc,cross=cross,
      energy=energy,momentum=momentum,temp=temp)
    out.with_suffix('.part.npz').replace(out)
    print(tag,'completed',round(time.monotonic()-start,2),'s',flush=True)
if __name__=='__main__':
    if len(sys.argv)==1:print(*tags(),sep='\n')
    else:run(sys.argv[1],*([.002,'half'] if sys.argv[2:] else []))

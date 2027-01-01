"""Postprocessing of local FCC, HCP and twin centres. Extracted from #324 contact/grains.py + detect.py."""
import itertools
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

_F = np.array([p for p in itertools.product((-1,0,1),repeat=3) if sum(x*x for x in p)==2])/np.sqrt(2.)
_G = Rotation.create_group('O').as_matrix()
def _unit(a):return a/np.maximum(np.linalg.norm(a,axis=-1,keepdims=True),1e-14)
def _ring(n,phi,r,z):
    t=2*np.pi*np.arange(n)/n+phi
    return np.column_stack([r*np.cos(t),r*np.sin(t),z*np.ones(n)])
_H = [np.vstack((_ring(6,0,1,0),_ring(3,phi,1/np.sqrt(3),np.sqrt(2/3)),
                 _ring(3,phi,1/np.sqrt(3),-np.sqrt(2/3)))) for phi in (-np.pi/6,np.pi/6)]
def _polar(a):
    u,_,vt=np.linalg.svd(a)
    u[..., :, -1]*=np.sign(np.linalg.det(u@vt))[...,None]
    return u@vt

def _fit(v,axes,ideal):
    # Match each observed bond to a distinct ideal site, then rotate by least squares.
    ids=((v@axes)@ideal.T).argmax(-1)
    ok=(np.diff(np.sort(ids,axis=1),axis=1)>0).all(1)
    ref=ideal[ids]
    R=_polar(v.transpose(0,2,1)@ref)
    err=np.sqrt(np.sum((v-ref@R.transpose(0,2,1))**2,axis=(1,2))/12)
    return np.where(ok,err,np.inf),R

def _local(x,tree,lim,cut):
    n=len(x)
    kind=np.zeros(n,np.int8); ori=np.full((n,3,3),np.nan); rms=np.full(n,np.inf)
    if n<13:return kind,ori,rms
    d,ii=tree.query(x,k=min(14,n))
    d0=d[:,1:13].mean(1)
    # Absolute ceiling rejects an inflated shell around a sparse centre.
    rc=d0*(1+np.sqrt(2))/2
    ok=(d[:,12]<rc)&(d[:,12]<=cut)&(d0>0)
    if n>=14:ok&=d[:,13]>rc
    ix=np.flatnonzero(ok)
    if not len(ix):return kind,ori,rms
    v=(x[ii[ix,1:13]]-x[ix,None])/d0[ix,None,None]
    dif=v[:,:,None]-v[:,None]
    adj=(np.sum(dif*dif,axis=3)<((1+np.sqrt(2))/2)**2).astype(np.int8)
    adj[:,np.arange(12),np.arange(12)]=0
    # Each bond's common-neighbour subgraph: 4 vertices, 2 edges,
    # chain length 1 (421) or 2 (422), respectively.
    edge=(adj@adj)*adj
    valid=(adj.sum(2)==4)&(edge.sum(2)==4)
    basal=edge.max(2)==2
    for typ,num in ((1,0),(2,6)):
        rows=np.flatnonzero(valid.all(1)&(basal.sum(1)==num))
        if not len(rows):continue
        vv=v[rows]; w=_unit(vv); ia=ix[rows]
        if typ==1:
            # A perpendicular pair of <110> directions gives two <100> axes.
            a=w[:,0]; b=w[np.arange(len(w)),np.abs(w@a[...,None])[:,:,0].argmin(1)]
            u=_unit(a+b); v3=_unit(np.cross(u,a-b))
            axes=np.stack((u,np.cross(v3,u),v3),axis=-1)
            e,R=_fit(vv,axes,_F)
            good=e<=lim
            ori[ia[good]]=R[good]
        else:
            basal_v=w[basal[rows]].reshape(-1,6,3)
            z=np.linalg.svd(basal_v,full_matrices=False)[2][:,-1]
            y=_unit(np.cross(z,basal_v[:,0]))
            axes=np.stack((np.cross(y,z),y,z),axis=-1)
            e=np.minimum(*[_fit(vv,axes,ideal)[0] for ideal in _H])
            good=e<=lim
        kind[ia[good]]=typ; rms[ia]=e
    return kind,ori,rms


def _match(rel,g=_G):
    tr=(rel.reshape(-1,9)@g.reshape(-1,9).T)
    return np.degrees(np.arccos(np.clip((tr.max(1)-1)*.5,-1,1))), g[tr.argmax(1)]


from itertools import permutations
axis=np.array([[1,1,1],[-1,1,1],[1,-1,1],[1,1,-1]])/np.sqrt(3)
twins=2*axis[:,:,None]*axis[:,None,:]-np.eye(3)
cos12=np.cos(np.deg2rad(12))
def bridges(x,k,O,tree=None):
    tree=tree or cKDTree(x)
    h=np.flatnonzero(k==2)
    indices=[]
    for m,nbr in zip(h,tree.query_ball_point(x[h],1.35)):
        f=[a for a in nbr if k[a]==1]
        indices.extend((m,a,b) for a,b in permutations(f,2))
    empty=(np.empty((0,3),int),np.empty((0,3)),np.empty(0))
    if not indices:return empty
    i,a,b=np.array(indices).T
    A=O[a];B=O[b];N=A@axis.T
    pa=np.einsum('ni,nij->nj',x[a]-x[i],N)
    pb=np.einsum('ni,nij->nj',x[b]-x[i],N)
    j,u=np.where(((pa>.5)&(pb<-.5))|((pa<-.5)&(pb>.5)))
    if not len(j):return empty
    err=_match((B[j].transpose(0,2,1)@A[j])@twins[u])[0]
    sel=err<=12
    return np.array([i[j],a[j],b[j]]).T[sel],N[j,:,u][sel],err[sel]
def centers(tr,N,e,bound=5):
    ids=np.unique(tr[e<=bound,0])
    if len(ids)==0:return ids,np.empty((0,3))
    H=np.zeros((max(ids)+1,3,3))
    S=e<=bound
    np.add.at(H,tr[S,0],N[S,:,None]*N[S,None,:])
    return ids,np.linalg.eigh(H[ids])[1][:,:,2]
def look(x):
    T=cKDTree(x)
    k,O,rms=_local(x,T,.15,1.35)
    tr,N,e=bridges(x,k,O,T)
    ids,n=centers(tr,N,e)
    return k,O,tr,N,e,ids,n

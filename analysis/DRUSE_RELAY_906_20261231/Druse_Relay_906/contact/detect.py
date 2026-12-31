"""Observer only. bridges, centers from Symmetry_906/defects.py."""
import numpy as np, csv
from scipy.spatial import cKDTree
from grains import _local,_polar
from relief import largest
from grains import _match
from itertools import permutations
from concurrent.futures import ProcessPoolExecutor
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
def rowfile(f,r):
    with open('results/'+f+'.csv','w') as h:
        w=csv.DictWriter(h,fieldnames=r[0].keys());w.writeheader();w.writerows(r)
def ids(v):
    return ' '.join(map(str,v))

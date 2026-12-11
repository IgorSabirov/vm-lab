"""Previous FCC bond geometry and stiffness assembly, from fcc_elastic_waves/point.py."""
import numpy as np
from scipy.sparse import coo_matrix

BONDS=[(1,1,0),(1,-1,0),(1,0,1),(-1,0,1),(0,1,1),(0,-1,1)]

def assemble(N,H):
    ids=np.full((N,N,H),-1)
    xyz=np.argwhere(np.indices(ids.shape).sum(axis=0)%2==0)
    nodes=len(xyz)
    ids[tuple(xyz.T)]=np.arange(nodes)
    starts=[]; ends=[]; directions=[]
    for edge in BONDS:
        target=xyz+edge
        valid=target[:,2]<H
        target=target[valid]
        target[:,:2]%=N
        starts.append(np.flatnonzero(valid))
        ends.append(ids[tuple(target.T)])
        directions.append(np.tile(edge,(len(target),1)))
    i=np.concatenate(starts); j=np.concatenate(ends); e=np.concatenate(directions)/np.sqrt(2)
    count=len(i)
    bonds,comp=np.nonzero(e)
    rows=np.r_[bonds,bonds]
    cols=np.r_[3*i[bonds]+comp,3*j[bonds]+comp]
    values=np.r_[-e[bonds,comp],e[bonds,comp]]
    B=coo_matrix((values,(rows,cols)),shape=(count,3*nodes)).tocsr()
    D=(B.T@B).tocsr()
    D.eliminate_zeros()
    return ids,xyz,i,j,B,D


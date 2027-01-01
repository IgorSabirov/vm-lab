"""Periodic decorated checkerboard in the orbital ordering of Rossi and Thinel."""
import numpy as np
from scipy import sparse
from pathlib import Path
DATA = Path(__file__).resolve().parent/'data'
T = .395
CARRIER = 1.
COUPLING = .2

def make_lattice(n, variant):
    """Four Al corners per Pd channel. Centre both the supercell and the defect on Pd."""
    if n%2!=1: raise ValueError('odd cell count required')
    vacant=variant!='clean'
    u=.25 if variant in ('scalar','full') else 0.
    m=1. if variant=='full' else 0.
    mid=n//2
    indices=np.arange(3*n*n).reshape(n,n,3)
    coords=np.array([(x-mid,y-mid,orb) for y in range(n) for x in range(n) for orb in range(3)])
    rows=[]; cols=[]; vals=[]
    def edge(i,j,t):
        rows.extend((i,j)); cols.extend((j,i)); vals.extend((t,np.conj(t)))
    for y in range(n):
        for x in range(n):
            _,a,b=indices[y,x]
            if vacant and (y,x)==(mid,mid): continue
            for dy in (0,1):
                for dx in (0,1):
                    corner=indices[(y+dy)%n,(x+dx)%n,0]
                    edge(a,corner,T*(2*dx-1))
                    edge(b,corner,T*(1-2*dy))
            if vacant and max(abs(y-mid),abs(x-mid))<=1:
                if u:
                    rows.extend((a,b)); cols.extend((a,b)); vals.extend((u,u))
                if m: edge(a,b,1j*m)
    h=sparse.coo_matrix((vals,(rows,cols)),shape=(3*n*n,3*n*n)).tocsr()
    keep=np.ones(h.shape[0],bool)
    if vacant: keep[indices[mid,mid,1:]]=False
    return h[keep][:,keep], coords[keep], np.flatnonzero(keep)

def mechanical(h):
    r=sparse.bmat([[h.real,-h.imag],[h.imag,h.real]],format='csr')
    k=(CARRIER*sparse.eye(r.shape[0])+COUPLING*r).tocsr()
    k.eliminate_zeros()
    return k

"""LAMMPS serial runs, all samples linked by ID. Energy, momentum and force-shifted LJ in reduced LJ units."""
import os
os.environ.setdefault("UCX_TLS","self")
os.environ.setdefault("OMP_NUM_THREADS","1")
from pathlib import Path
import sys, csv, numpy as np, ctypes as ct, itertools as it
from scipy.spatial import cKDTree
from scipy.special import betaincc
here=Path(__file__).resolve().parent
a=4**(1/3); L=4*a; N=256; U=1.5*(N-1)*.06
basis=np.array([[0,0,0],[0,.5,.5],[.5,0,.5],[.5,.5,0]])
sites=a*((np.array(list(it.product(range(4),repeat=3)))[:,None,:]+basis).reshape(-1,3)+.1)
tree=cKDTree(sites,boxsize=L)
origin=4*(2*16+2*4+2);other=origin+3
core=np.linalg.norm(sites-sites[origin],axis=1)<.8*a
assert core.sum()==13 and core[other]
def init(seed,defect,hot):
    x=sites.copy()
    if defect:
        x[origin]=sites[origin]-[.27*a,0,0]
        x[other]=sites[origin]+[.27*a,0,0]
    v=np.random.default_rng(seed).standard_normal((N,3));v-=v.mean(axis=0)
    v*=np.sqrt(2*U/np.sum(v*v))
    if hot:
        c=np.zeros_like(v);c[core]=v[core]-v[core].mean(axis=0)
        v=(v-c)*np.sqrt(2*U*.495/np.sum((v-c)**2))+c*np.sqrt(2*U*.505/np.sum(c*c))
    assert np.linalg.norm(v.sum(0))<1e-11 and abs(np.sum(v**2)-2*U)<1e-11
    return x,v
def wrap(x):return x-L*np.rint(x/L)
def ws(x):return np.bincount(tree.query(x%L)[1],minlength=N)
def share(v):
    q=v[core]-v[core].mean(axis=0)
    return np.sum(q*q)/np.sum(v*v)
def logprob(f,w=.01):
    j=int(np.floor(f/w+1.e-12))
    p=betaincc(18,364.5,j*w)-betaincc(18,364.5,(j+1)*w)
    if p>1e-250:return np.log(p)
    # Exact finite sum for the survival probability I_(1-x)(364.5,18).
    def tail(x):
        if x>=1:return -np.inf
        r=s=1.
        for k in range(1,18):
            r*=(363.5+k)*x/k
            s+=r
        return 364.5*np.log1p(-x)+np.log(s)
    h=tail(j*w)
    return h+np.log1p(-np.exp(tail((j+1)*w)-h))

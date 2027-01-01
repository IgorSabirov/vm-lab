"""Initial condition of the 256-atom LJ experiment."""
import itertools as it
import numpy as np
a=4**(1/3); L=4*a; N=256; U=1.5*(N-1)*.06
basis=np.array([[0,0,0],[0,.5,.5],[.5,0,.5],[.5,.5,0]])
sites=a*((np.array(list(it.product(range(4),repeat=3)))[:,None,:]+basis).reshape(-1,3)+.1)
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

"""Single realizations. The only change to engine is to also expose proton and D abundances."""
import os, sys, csv, time, json, math
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
ROOT=Path(__file__).resolve().parent
RES=ROOT/'results'
SRC=Path(os.environ['R131']).resolve()
WORK=Path(os.environ['PROFILE']).resolve()
os.chdir(WORK)
sys.path[:0]=[str(SRC),str(WORK)]
import core as c, phase as p, coupling as cp
e=c.E
SCALES=[.25,.5,1.,2.,4.,8.,16.,32.,64.]
def event(s,i,h,b):
    t=cp.markers[cp.motif('B',i),h]
    return (float(t),cp.E['B',s,(i+b*s)%24]) if t else (0.,0)
EVENTS=sorted({event(s,i,h,b) for s in [-1,1] for i in range(24) for h in range(8) for b in range(2)}-{(0.,0)})
def save(file,rows):
    with open(RES/file,'w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def args(F,t,E,q=800,law=None,om=.02230):
    if law is None:law=(np.array([float(t or cp.begin)]),np.array([E/24.]))
    return dict(word='B',w=om,q=q,table='L',F=F,lam=1.,law=law,birth=cp.begin,details=True)
def bg(kw):
    tr=np.empty((8*kw['q']+2400,10))
    c.lib.setup(1.,-1,0,None,len(tr),tr.ctypes.data)
    e.solve(**kw)
    return tr[:c.lib.used()].copy()
def xgrid(n):return np.linspace(0,c.XEND,n)
def z(tr,n):return CubicSpline(tr[:,0],tr[:,2])(xgrid(n))
def run(kw,rates,scheme='A'):
    n=len(rates)
    sp=np.ascontiguousarray(CubicSpline(xgrid(n),np.c_[np.log(rates),np.zeros(n)]).c.transpose(1,2,0))
    c.lib.setup(1.,2 if scheme=='A' else 3,n,sp.ctypes.data,0,None)
    a,kt=e.solve(**kw)
    assert a[4]<1.e-8
    return dict(zip(['D5','Y','Li10','Neff','mass','Tmax','Tmin','Li_direct','Be7','jump','mis','Tbirth','rad','nH','nD'],a))
@lru_cache(None)
def zero(n):
    T=c.temperatures(n)
    _,_,ze,mean=p.neutrino(T)
    return z(bg(args(0,0,0,1600)),n)+np.log(ze/mean)
def ratio(tr,n):
    T=c.temperatures(n)
    _,_,ze,mean=p.neutrino(T)
    return np.exp(z(tr,n))*ze/mean
@lru_cache(None)
def therm(n):return p.thermal(c.temperatures(n))
def direct(r,nodes=160,dist=True):
    T=c.temperatures(len(r))
    return p.safeweak(p.physics(T,r,nodes,dist),therm(len(r)))
def make_node(a):
    n,offset=a
    return direct(np.exp(zero(n)+offset))
def nodes(n):
    return RES/('weak_nodes_%d.npz'%n)
def build_nodes(n=801,workers=6):
    offsets=np.arange(-10,2)*.0002
    with ProcessPoolExecutor(max_workers=workers) as pool:
        vals=list(pool.map(make_node,[(n,k) for k in offsets]))
    np.savez_compressed(nodes(n),offsets=offsets,rates=np.array(vals),zero=zero(n),T=c.temperatures(n))
@lru_cache(None)
def interp(n):
    with np.load(nodes(n)) as f:
        return f['offsets'],CubicSpline(f['offsets'],np.log(f['rates'])).c,f['zero']
def weak(r):
    a,b,ref=interp(len(r));d=np.log(r)-ref
    assert d.min()>=a.min() and d.max()<=a.max(),(d.min(),d.max())
    i=np.clip(np.searchsorted(a,d)-1,0,len(a)-2)
    v=b[:,i,np.arange(len(i))];u=(d-a[i])[:,None]
    return np.maximum(np.exp(((v[0]*u+v[1])*u+v[2])*u+v[3]),1e-25)
def solve_one(a):
    f,t,d,q,n,scheme=a
    k=args(f,t,d,q)
    tr=bg(k)
    r=ratio(tr,n)
    rates=weak(r)
    y=run(k,rates,scheme)
    assert len(y)==15
    return dict(F=f,t=t,E=d,q=q,n=n,scheme=scheme,**y)
def scan(out='histories.csv',q=800,n=801,scheme='A',scales=SCALES,workers=7):
    raw=[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for f in [0.]+list(scales):
            start=time.time()
            jobs=[(f,t,d,q,n,scheme) for t,d in (EVENTS if f else [(0.,0)])]
            raw.extend(pool.map(solve_one,jobs,chunksize=3))
            print('F',f,'done',len(raw),round(time.time()-start,2),flush=True)
            save(out,raw)
if __name__=='__main__':
    build_nodes()
    scan()

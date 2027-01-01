from pathlib import Path
import sys,csv,ctypes as c,subprocess,tempfile
import numpy as np
from scipy.integrate._ivp.rk import DOP853
src=Path(__file__).resolve().parents[1]/'inputs/M1'
out=Path(sys.argv[1])
def integrate(x,hmax,lib):
    n=25;cap=58
    coeff=np.concatenate([DOP853.A.ravel(),DOP853.B,DOP853.E5[:12],DOP853.E3[:12]])
    assert DOP853.E5[12]==DOP853.E3[12]==0
    mat=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
    lib.adaptive.argtypes=[c.c_int,mat,c.c_double,c.c_double,c.c_double,c.c_int,c.c_int,c.c_int,mat,mat,mat]
    T=np.full((len(x),7,cap),np.nan);V=np.zeros((len(x),n))
    assert lib.adaptive(len(x),np.ascontiguousarray(x),.006,1e-13,hmax,n,0,cap,T,V,coeff)==0
    assert np.all(V>0) and np.all(np.diff(T[:,0,:n],axis=1)>0)
    return np.stack([np.diff(T[:,0,:n],axis=1,prepend=0.),V],axis=-1)
def vals(a):
    return np.linalg.svd(a,compute_uv=False)
m=np.load(src/'sums.npz');raw=np.load(out/'m1_local_raw.npz')
X=raw['X'];Y=raw['Y'];steps=raw['steps'];control=raw['control']
def project(k):
    t=np.zeros((24,16))
    for i in range(8):
        t[:,2*i:2*i+2]=m['W'][i:,2*i:2*i+2]
        basis=m['U'+str(i+1)][:,:k]
        Z=basis.T@t[1:]
        t=basis@Z
    return Z
def j(y,h):
    return ((y[0,:,:8]-y[1,:,:8])/(2*h)).reshape(7,16).T
with (out/'state_rank.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['row','k','smax','s7','J_diff','control','resolved_rank','s7_over_floor'])
    for i in range(len(X)):
        for k in [6,7,11,14,16]:
            M=project(k)
            z=M@j(Y[i,-1],steps[-1]);v=vals(z)
            d=vals(z-M@j(Y[i,-2],steps[-2]))[0]
            c0=vals(z-M@j(control[i],steps[-1]))[0]
            floor=max(d,c0)
            w.writerow([i,k,v[0],v[6] if k>=7 else 0,d,c0,int(sum(v>10*floor)),v[6]/floor if k>=7 else 0])
h=np.array([.008,.004,.002,.001])
prep=X[-1]+np.array([1.,-1.])[None,:,None]*h[:,None,None]*np.array([0,1,-1,0,0,0,0])[None,None,:]
with tempfile.TemporaryDirectory() as td:
    so=Path(td)/'M.so'
    subprocess.run(['g++','-O3','-std=c++17','-shared','-fPIC','-fopenmp',str(src/'guarded.cpp'),'-o',str(so)],check=True)
    lib=c.CDLL(str(so))
    series=np.array([integrate(np.vstack((X[-1],prep.reshape(-1,7))),cap,lib) for cap in [.0008,.0004]])
    np.savez_compressed(out/'sym_raw.npz',steps=h,X=X[-1],series=series)
d=series[:,1:,8:24,0]-series[:,0:1,8:24,0]
with (out/'sym.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['eps_rad_s','rms_even_ns','max_odd_difference_ns','max_solver_difference_ns','local_power'])
    last=None
    for i,t in enumerate(h):
        norm=lambda z:np.sqrt(np.mean(z*z))*1e9
        v=norm(d[0,2*i:2*i+2].mean(axis=0))
        w.writerow([t,v,abs(d[0,2*i]-d[0,2*i+1]).max()*1e9,abs(d[0,2*i:2*i+2]-d[1,2*i:2*i+2]).max()*1e9,np.log2(last/v) if last is not None else None])
        last=v

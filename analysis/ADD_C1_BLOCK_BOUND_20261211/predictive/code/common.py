from pathlib import Path
import sys,csv,ctypes as c,subprocess,tempfile
import numpy as np
from scipy.integrate._ivp.rk import DOP853
src=Path(__file__).resolve().parents[1]/'inputs/M1'
out=Path(sys.argv[1])
def integrate(x,hmax,lib,n=25):
    cap=58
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
m=np.load(src/'sums.npz');raw=np.load(src/'m1_local_raw.npz')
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
def init():
    td=tempfile.TemporaryDirectory()
    so=Path(td.name)/'M.so'
    subprocess.run(['g++','-O3','-std=c++17','-shared','-fPIC','-fopenmp',str(src/'guarded.cpp'),'-o',str(so)],check=True)
    lib=c.CDLL(str(so));td.cleanup()
    return lib
def write(name,columns,rows):
    with (out/name).open('w') as f:
        w=csv.writer(f);w.writerow(columns.split());w.writerows(rows)
def rms(z):
    return np.sqrt(np.mean(z*z,axis=-1))*1e9
def read(z,k):
    if k==0:return z[...,8:24,0]
    return z[...,:8,:].reshape(*z.shape[:-2],16)@project(k).T
def null(a):
    u,s,vt=np.linalg.svd(a)
    v=vt[-1]
    return v*np.sign(v[abs(v).argmax()])
def partial(i,a=-1):
    return project(6)@j(Y[i,a],steps[a])
def classify(d,c0):
    return 'different' if d>max(.001,10*c0) else ('same' if d+10*c0<.001 else 'uncertain')

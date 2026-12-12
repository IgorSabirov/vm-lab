from pathlib import Path
import numpy as np,ctypes as c,subprocess,tempfile,sys,csv,json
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
raw=np.load(src/'old_A_test_250.npz')
X=raw['x'][:4]
assert float(raw['delta'])==.006
sym=X[0].copy()
sym[1:4]=sym[1:4].mean();sym[4:]=sym[4:].mean()
X=np.vstack([X,sym])
H=np.load(src/'sums.npz')['W'][8:,:16]
steps=np.array([.002,.001,.0005,.00025])
with tempfile.TemporaryDirectory() as td:
    so=Path(td)/'M.so'
    subprocess.run(['g++','-O3','-std=c++17','-shared','-fPIC','-fopenmp',str(src/'guarded.cpp'),'-o',str(so)],check=True)
    lib=c.CDLL(str(so))
    perturb=X[:,None,None,None,:]+np.eye(7)[None,None,None,:,:]*np.array([1.,-1.])[None,None,:,None,None]*steps[None,:,None,None,None]
    Y=integrate(perturb.reshape(-1,7),.0008,lib).reshape(5,4,2,7,25,2)
    control=integrate(perturb[:,-1].reshape(-1,7),.0004,lib).reshape(5,2,7,25,2)
    y0=integrate(X,.0008,lib)
    ref=np.diff(raw['events'][0,:4,0,:25],prepend=0.,axis=1)
    print('max unperturbed period difference vs archive s',abs(y0[:4,:,0]-ref).max())
np.savez_compressed(out/'m1_local_raw.npz',X=X,steps=steps,base=y0,Y=Y,control=control)
def jac(o,h):
    dx=(o[0]-o[1])/(2*h)
    past=dx[:,:8,:].reshape(7,16).T
    return dict(past_Pv=past,past_P=past[::2],future_P=dx[:,8:24,0].T,linear_past_contribution=H@past)
with (out/'local.csv').open('w') as f:
    write=csv.writer(f)
    write.writerow(['row','map','h']+['s'+str(i) for i in range(1,8)]+['J_diff','step_control','resolved_rank'])
    for i in range(5):
        old={}
        for k,h in enumerate(steps):
            J=jac(Y[i,k],h)
            for name,z in J.items():
                s=vals(z);diff=vals(z-old[name])[0] if old else None
                ctrl=vals(z-jac(control[i],h)[name])[0] if k==3 else None
                rank=int(sum(s>10*max(diff,ctrl))) if k==3 else None
                write.writerow([i,name,h,*s,diff,ctrl,rank])
                if k==3:print(i,name,'sigma7=%.3g diff=%.3g ctrl=%.3g rank=%d'%(s[-1],diff,ctrl,rank))
            old=J

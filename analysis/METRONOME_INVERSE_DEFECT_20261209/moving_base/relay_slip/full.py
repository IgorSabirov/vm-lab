from pathlib import Path
import numpy as np
import ctypes, subprocess, os
ROOT=Path(__file__).resolve().parent
D=ROOT/'data'
def library(name):
    so=ROOT/('_'+name+'.so'); src=ROOT/(name+'.cpp')
    if not so.exists() or so.stat().st_mtime<src.stat().st_mtime:
        tmp=ROOT/f'tmp-{name}-{os.getpid()}.so'
        subprocess.run(['g++','-O3','-std=c++17','-fPIC','-shared',str(src),'-o',str(tmp)],check=True)
        os.replace(tmp,so)
    return ctypes.CDLL(str(so))
vec=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
ivec=np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS')
I=ctypes.c_int; F=ctypes.c_double
native=library('full').particles
native.argtypes=[I,I,vec,ivec,I,F,F,I,vec,ivec,vec,vec,I];native.restype=I
def run(y,T,h,history=0):
    n=1000;k=700
    # Detected events are needed only for short full-ensemble intervention checks.
    save_after=0 if history==0 else T+1
    cap=round(T*.6)+6 if history==0 else 1
    ticks=np.empty((n,cap));cnt=np.zeros(n,np.int32);diag=np.zeros(2)
    out=np.empty((max(1,history),1+3*n))
    ret=native(n,k,np.ascontiguousarray(y[:1+2*n]),np.ascontiguousarray(y[1+2*n:],np.int32),
               round(T/h),h,save_after,cap,ticks,cnt,diag,out,history)
    if ret:raise RuntimeError(ret)
    return out,[row[:c] for row,c in zip(ticks,cnt)]
def captured(h):
    n=1000;seed=5000;eps=1e-8
    rng=np.random.default_rng(seed)
    def mirror(x):return np.column_stack((x,-x)).ravel()
    y=np.r_[eps,mirror(rng.uniform(-.24,.24,n//2)),mirror(rng.uniform(-.9,.9,n//2))-eps,mirror(rng.choice([-1,1],n//2))]
    # Same mirrored preparation and kick as the previous 1000-slider series.
    out,_=run(y,24000,h,round(12/h))
    np.savez_compressed(D/'captured.npz',rows=out,h=h)
    for sl in (slice(0,300),slice(300,1000)):
        print('internal spreads q, v, s',*[np.ptp(out[:,1+j*n:1+(j+1)*n][:,sl],axis=1).max() for j in range(3)],flush=True)
if __name__=='__main__':captured(.025)

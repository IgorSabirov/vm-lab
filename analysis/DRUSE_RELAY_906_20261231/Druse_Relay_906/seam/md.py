"""One-component LJ, free boundaries, shifted force at 2.30. Units epsilon=sigma=m=1."""
from pathlib import Path
import ctypes as ct
import numpy as np
lib=ct.CDLL(str(Path(__file__).resolve().with_name("lj_core.so")))
p=np.ctypeslib.ndpointer(dtype=np.float64,flags="C_CONTIGUOUS")
i,d=ct.c_int,ct.c_double
lib.run_lj.argtypes=[i,p,p,d,i,i,i,i,d,d,p,p,p];lib.run_lj.restype=i
def run(x,v,dt=.004,blocks=250,save=5,warm=225,temp=.215,alpha=.62):
    """Runs for blocks × 0.24. From warm+1 the target is .055 and strength .60.
    With alpha=0 no rescaling occurs in any block. Outputs states after 0,save,...,blocks.
    Thermo columns j,f,Tbefore,target,Ebefore,EafterNVE,EafterThermo.
    """
    x=np.ascontiguousarray(x,dtype=float);v=np.ascontiguousarray(v,dtype=float)
    if not (x.ndim==2 and x.shape==v.shape and len(x)>1 and x.shape[1]==3 and np.isfinite(x).all() and np.isfinite(v).all()):raise ValueError("invalid positions or velocities")
    if not (dt>0 and np.isfinite(dt) and save>=1 and blocks>=0 and warm>=0 and 0<=alpha<=1 and temp>=0 and np.isfinite(temp)):raise ValueError("invalid schedule")
    stride=round(.24/dt)
    if abs(stride*dt-.24)>1.e-12:raise ValueError("0.24/dt must be an integer")
    xs=np.empty((1+(blocks+save-1)//save,*x.shape),dtype=np.float64); vs=np.empty_like(xs)
    th=np.empty((blocks,7),dtype=np.float64)
    err=lib.run_lj(len(x),x,v,dt,stride,blocks,save,warm,temp,alpha,xs,vs,th)
    if err:raise ArithmeticError("singularity or invalid temperature, code",err)
    return xs,vs,th

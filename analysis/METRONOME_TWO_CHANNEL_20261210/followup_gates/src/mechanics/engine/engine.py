from ctypes import CDLL, POINTER, c_double, c_int
from pathlib import Path
import numpy as np

base=Path(__file__).resolve().parent
lib=CDLL(str(base/"dynamics.so"))
ptr=POINTER(c_double)
lib.advance.argtypes=[ptr,c_double,c_int,c_double,c_int,c_int,ptr]
lib.latch.argtypes=[ptr,c_double,c_int]
lib.matrices.argtypes=[ptr,c_double,ptr,ptr]
def p(a):
    return a.ctypes.data_as(ptr)
def run(y,r,seconds,dt=.002,mask=0,stride=10):
    """Return true sample times, states, and endpoint. Exact duration by adjusting dt."""
    y=np.array(y,dtype=float,copy=True)
    if seconds==0: return np.array([0.]),y[None,:],y.copy()
    steps=max(1,round(seconds/dt)); step=seconds/steps
    out=np.empty((steps//stride+1,12));out[0]=y
    lib.advance(p(y),r,mask,step,steps,stride,p(out[1:]) if len(out)>1 else None)
    t=np.arange(len(out))*stride*step
    if steps%stride: t=np.r_[t,seconds];out=np.vstack([out,y])
    return t,out,y
def latch(y,r,mask):
    y=y.copy();lib.latch(p(y),r,mask);return y
def crossings(t,x,up=True):
    a=x if up else -x
    i=np.flatnonzero((a[:-1]<0)&(a[1:]>=0))
    return t[i]-a[i]*(t[i+1]-t[i])/(a[i+1]-a[i])
def tickphase(t,Y,query):
    result=[]
    for j in range(3):
        times=crossings(t,Y[:,3+j])
        result.append(np.interp(query,times,np.arange(len(times)),left=np.nan,right=np.nan))
    return np.array(result).T
def wrap(x): return (x+.5)%1.-.5
def assess(t,Y):
    end=t[-1]; grids=np.linspace(end-15,end-1,300)
    ph=tickphase(t,Y,grids)
    gaps=wrap(np.roll(ph,-1,axis=1)-ph)
    scores=[np.max(abs(wrap(gaps-x))) for x in (0,1/3,-1/3)]
    best=np.argmin(scores)
    return (('zero','plus','minus')[best] if scores[best]*360<3 else 'unsettled',scores[best]*360,
            *np.degrees(np.angle(np.mean(np.exp(2j*np.pi*gaps),axis=0))))
def initial(ph):
    ph=np.asarray(ph)
    return np.r_[np.zeros(3),.72*np.cos(ph),np.zeros(3),-.72*11.1*np.sin(ph)]

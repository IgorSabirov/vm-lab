import numpy as np, ctypes as ct,os
from pathlib import Path
lib=ct.CDLL(os.environ['TICKLIB'])
p=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
lib.run.argtypes=[p,ct.c_double,ct.c_int,ct.c_int,p,p]
g=9.81; b=.0086*.027-.019*.025; I=.0086*.027**2+.019*.025**2
M=.12+7*(.13+.019+.0086); K=M*g/.35; C=M*.047
fac=np.array([1]+[1.006]*3+[.994]*3)**2
def start(s,x=0,v=0):
    y=np.zeros(16);y[9:]=7.8;y[10:13]=s;y[0]=x;y[8]=v;return y
def run(y,N=3,h=.000125):
    cap=2*N+30;ev=np.full((7,cap),np.nan); z=np.zeros((N,16))
    err=lib.run(np.ascontiguousarray(y,dtype=float),h,N,cap,ev,z)
    if err:raise ValueError(err)
    return [e[e<=ev[0,N-1]+1.e-10] for e in ev],z
def phases(ev):
    tt=np.r_[0.,ev[0]]
    return [np.interp(x,tt,np.arange(len(tt))) for x in ev]
def code(ev):
    return tuple(tuple(np.floor(y*100+.5).astype(int).tolist()) for y in phases(ev))
def steer(speed,x,v,h,q0=None):
    from scipy.optimize import root
    def fun(u):
        ev,z=run(start(speed,u[0],5*u[1]),3,h)
        return np.array([z[-1,0]-x,(z[-1,8]-v)/5])
    ans=root(fun,np.zeros(2) if q0 is None else q0,tol=1e-10)
    init=start(speed,ans.x[0],5*ans.x[1])
    ev,z=run(init,3,h)
    if max(abs(ans.fun))>2e-12:raise ValueError(ans)
    return init,ev,z[-1]

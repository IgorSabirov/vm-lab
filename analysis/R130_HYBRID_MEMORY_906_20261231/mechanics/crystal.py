"""LJ dynamics from ThermoColour. Cache common physical paths, not amplitudes."""
from functools import lru_cache
from pathlib import Path
import ctypes as C
import numpy as np
import sim
P=C.c_void_p
lib=C.CDLL(str(Path(__file__).with_name("dynamics.so")))
lib.create.argtypes=[C.c_double,P];lib.create.restype=P
lib.destroy.argtypes=[P];lib.destroy.restype=None
lib.block.argtypes=[P,P,P,C.c_double,C.c_int,C.c_int,P,P,P,C.c_int];lib.block.restype=None
core=sim.core.astype('i')
def move(x,v,s,rate):
    x=x.copy();v=v.copy()
    ns=rate//8
    obj=lib.create(sim.L,x.ctypes.data)
    b=np.empty((ns,6));z=np.zeros(ns)
    lib.block(obj,x.ctypes.data,v.ctypes.data,s/rate,ns,1,core.ctypes.data,z.ctypes.data,b.ctypes.data,0)
    lib.destroy(obj)
    return x,v,b
def reflect(x,v,on):
    r=sim.wrap(x[168]-x[171]);e=r/np.linalg.norm(r)
    d=float((v[168]-v[171])@e)
    if on:
        u=v.copy();u[168]-=d*e;u[171]+=d*e
        assert abs(np.sum(u**2)-np.sum(v**2))<1e-10 and max(abs(u.sum(0)-v.sum(0)))<1e-10
        v=u
    return v,d
@lru_cache(None)
def evolve(s,rate,path,seed=202612303):
    if not path:
        x,v=sim.init(seed,1,True)
        return x,v,False,0.,0.,0.
    x,v,_,_,_,_=evolve(s,rate,path[:-1],seed)
    if s<0:v,d=reflect(x,v,path[-1])
    x,v,b=move(x,v,s,rate)
    if s>0:v,d=reflect(x,v,path[-1])
    E=b[:,0]+b[:,1]+b[:,4]
    return x,v,d*s>0,d,float(min(E)),float(max(E))
def active(b):
    j=next(i for i,m in enumerate(b) if m&64)
    m=b[j]&15
    return j, bool((m&10) and (m&5)!=((m&10)>>1))
def exchange(b,j):
    m=b[j]
    return b[:j]+bytes([(m&112)|((m&5)<<1)|((m&10)>>1)])+b[j+1:]
def gate(b,s,path,rate):
    j,on=active(b)
    path=path+(int(on),)
    if evolve(s,rate,path)[2] and on:b=exchange(b,j)
    return b,path

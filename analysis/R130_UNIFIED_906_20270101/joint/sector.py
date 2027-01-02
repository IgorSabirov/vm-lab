"""One physical key for one configuration. No time, comparator or tolerance."""
from functools import lru_cache
import ctypes as ct
import math
import os
from pathlib import Path
import tempfile
import subprocess
import numpy as np
from .. import crystal

@lru_cache(maxsize=1)
def _load():
    path=Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as w:
        so=Path(w)/'grid.so'
        subprocess.run([os.environ.get('CXX','g++'),'-O3','-std=c++17','-fPIC','-shared',
            '-ffp-contract=off','-fno-math-errno','-I',str(path.parent),str(path/'dyadic.cpp'),'-o',str(so)],check=True)
        lib=ct.CDLL(str(so))
    arr=np.ctypeslib.ndpointer(np.float64,ndim=2,shape=(256,3),flags='C_CONTIGUOUS,WRITEABLE')
    lib.advance_dyadic.argtypes=[ct.c_double,arr,arr,ct.c_int,ct.c_int,ct.c_int]
    lib.advance_dyadic.restype=ct.c_int
    return lib

def advance(x,v,s,rate,bits):
    if not bits:return crystal.move(x,v,s,rate)[:2]
    x=x.copy(); v=v.copy()
    status=_load().advance_dyadic(crystal.sim.L,x,v,s,rate,bits)
    if status:raise ArithmeticError(('dyadic step range, rounding or grid',status))
    return x,v

def reflect(x,v,write,bits):
    if not bits:return crystal.reflect(x,v,write)
    # Rotate the relative velocity onto its normal axis with reversible
    # shears. Equal and opposite increments conserve total pair momentum.
    # Sign is read from this same component *before* exchanging it.
    r=crystal.sim.wrap(x[168]-x[171])
    m=int(np.argmax(np.abs(r)))
    if not abs(r[m])>0: raise ArithmeticError('degenerate normal')
    sign=1 if r[m]>0 else -1
    scale=1<<bits
    a=[int(t*scale) for t in v[168]]
    b=[int(t*scale) for t in v[171]]
    def shear(i,j,c):
        h=round((a[j]-b[j])*(.5*c))
        a[i]+=h;b[i]-=h
        if max(abs(a[i]),abs(b[i]))>=2**52:raise OverflowError('reflection out of range')
    actions=[]
    u=abs(r[m])
    for j in range(3):
        if j==m:continue
        y=sign*r[j]
        if y:
            length=math.hypot(u,y)
            t=y/(length+u)
            actions.extend(((m,j,t),(j,m,-y/length),(m,j,t)))
            u=length
    for op in actions:shear(*op)
    d=sign*(a[m]-b[m])/scale
    if not write:return v,d
    a[m],b[m]=b[m],a[m]
    for i,j,c in reversed(actions):shear(i,j,-c)
    w=v.copy()
    w[168]=np.array(a)/scale; w[171]=np.array(b)/scale
    return w,d

def physical(x,v):
    # The dictionary verifies byte equality even in case of hash collision.
    # Canonicalize signed zeros. Fixed arrays have named atoms in fixed order.
    result=[]
    for a in (x,v):
        if a.shape!=(256,3) or a.dtype!=np.float64 or not np.isfinite(a).all():
            raise ValueError('invalid mechanical coordinate')
        result.append((a+0.).tobytes(order='C'))
    return tuple(result)

class Body:
    def __init__(self,seed=202612303,rate=1024,bits=46):
        if bits!=0 and (type(bits)!=int or not 16<=bits<=48):
            raise ValueError('bits=0 for unmodified Verlet or 16..48 for dyadic')
        self.rate=rate
        self.bits=bits
        self.start=crystal.sim.init(seed,1,True)
        if bits:self.start=tuple(np.rint(a*(1<<bits))/(1<<bits) for a in self.start)
        self.states=[]
        self.ids={}
        self.cache={}
        self.intern(*self.start)

    def intern(self,x,v):
        key=physical(x,v)
        if key not in self.ids:
            self.ids[key]=len(self.states)
            for a in (x,v):a.flags.writeable=False
            self.states.append((x,v))
        return self.ids[key]

    def move(self,i,s,write):
        k=(i,s,bool(write))
        if k not in self.cache:
            x,v=self.states[i]
            if s==1:x,v=advance(x,v,1,self.rate,self.bits)
            v,d=reflect(x,v,write,self.bits)
            read=-d if s==1 and write else d
            if s==-1:x,v=advance(x,v,-1,self.rate,self.bits)
            self.cache[k]=(self.intern(x,v),read)
        return self.cache[k]

@lru_cache(maxsize=4)
def body(seed,rate,bits=46):
    return Body(seed,rate,bits)

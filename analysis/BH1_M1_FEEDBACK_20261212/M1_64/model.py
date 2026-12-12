import numpy as np,ctypes as ct,math
from pathlib import Path
from functools import lru_cache
root=Path(__file__).resolve().parent
fun=ct.CDLL(str(root/'cycle.so')).period
arr=np.ctypeslib.ndpointer(np.float64,ndim=1,flags='C_CONTIGUOUS')
fun.argtypes=[arr,ct.c_int]+[ct.c_double]*7+[arr]
fun.restype=ct.c_int
at=41.575e-6;astar=41.574865357719017e-6
J=.019*.025**2+.0086*.027**2
U=np.empty(0)
@lru_cache(None)
def prep(n,branch):
 p=root/'waves'/f'{n}{branch}'
 return np.fromfile(str(p)+'.incident'),np.loadtxt(str(p)+'.events')
def cycle(W,t,v,alpha=0,target=0,tau=.005,jitter=0,step=7.e-5):
 y=np.empty(9);k=fun(W,len(W),t,v,alpha,target,tau,jitter,step,y)
 if k<=0:raise ValueError((k,t,v,target))
 return y
def score(v,x,y):return .94250965-(v/x)**2 + 2.2521081932179547*((y/x)**2-.97797416587227193)
names='tick time_start v_start alpha_start old5 old3 D bit command jitter P v alpha Wesc Wfield Q dK error loss_per_k'.split()
def chain(n,case,a=at,tau=.005,step=7e-5,nt=64,tweak='',mode='normal',init=None,noise=None):
 f,m=case
 if init is None:
    W,s=prep(n,f+tweak);e=prep(n,m+tweak)[1]
    bank=s[:5,2].copy(); bank[[0,2]]=e[[0,2],2]
    t=s[5,1];v=prep(n,'A'+tweak)[1][5,2];angle=0.
 else: W,t,v,bank,angle=init
 z=np.zeros((nt,len(names)))
 for i in range(nt):
    d=score(v,bank[0],bank[2])
    if mode=='centred' and i: d-=score(1.,1.,1.)
    bit=int(d>0)
    target=a*(1-2*bit)
    if mode=='zero' or (mode=='once' and i):target=0.
    if mode=='keep' and i:target=z[0,8]
    if mode=='forced' and i:target=a
    if mode=='reset' and i:angle=0.
    w=0. if noise is None else noise[i]
    out=cycle(W,t,v,angle,target,tau,w,step)
    z[i]=[7+i,t,v,angle,bank[0],bank[2],d,bit,target,w,*out]
    bank=np.r_[bank[1:],v]
    t+=out[0];v,angle=out[1:3]
 return z

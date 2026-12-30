"""Common numerical definitions from Q7_Reserve, phase kick removed."""
import sys, os, math, pathlib, csv
import numpy as np
from scipy.special import entr
from scipy.sparse import coo_matrix
from pathlib import Path
ROOT, LIB, DEST=map(Path,sys.argv[1:4])
R=int(sys.argv[4]); sys.path.insert(0,str(ROOT/'src'))
from evolution import build,shell,words
import ctypes
from numpy.ctypeslib import ndpointer
op=ctypes.CDLL(str(LIB.resolve())).step
i32=ndpointer(np.int32,flags="C_CONTIGUOUS")
f64=ndpointer(np.float64,flags="C_CONTIGUOUS")
op.argtypes=[ctypes.c_int,ctypes.c_int,i32,i32,f64,f64,ctypes.c_double,ctypes.c_int]
op.restype=ctypes.c_double
tau=math.sqrt(32*math.log(2)/151)
A,B,V,d,(idx,geo,load,fo,layer)=build(R,2,True)
del B
A.setdiag(A.diagonal()-4); A.sort_indices()
dims=A.shape[0]
print('R,dim,tau',R,dims,tau,flush=True)
LMI=np.array([i for i,a in enumerate(words) if a&1 and not a&64])
RMI=np.array([words.index(words[i]^65) for i in LMI])
pair=np.array([(a&1)+((a>>5)&2) for a in words])
def mutual(x):
    W=x.reshape(35,d)
    p=np.bincount(pair,weights=np.sum(abs(W)**2,axis=1))
    z=np.vdot(W[LMI],W[RMI])
    g=np.hypot(p[1]-p[2],2*abs(z))
    h=lambda w:entr(np.clip(w,0,1)).sum()/math.log(2)
    return h([p[0]+p[1],p[2]+p[3]])+h([p[0]+p[2],p[1]+p[3]])-h([p[0],p[3],(p[1]+p[2]+g)/2,(p[1]+p[2]-g)/2])
ops=[]
for j,(q,f) in enumerate(fo):
    s=np.flatnonzero(q<d)
    ops.append(coo_matrix((f[s],(s,q[s])),shape=(d,d)).tocsr())
def vec(x):
    w=x.reshape(35,d); p=abs(w)**2
    pg=np.array([np.bincount(geo,weights=b,minlength=int(geo.max())+1) for b in p])
    F=np.einsum('sg,sgj->j',pg,load[:,:pg.shape[1],:])
    a=[];z=[]
    for j,opj in enumerate(ops):
        q=w.conj()*(opj@w.T).T
        a.append(q.sum()); z.append((q*load[:,geo,j]).sum())
    return F,np.array(a),np.array(z),p.sum(0)
def obs(x):
    F,a,z,p=vec(x)
    N=layer@p
    U=np.vdot(a,a).real
    Z=z.sum(); M=F@a
    E=np.vdot(x,A@x).real+4*p.sum()
    return dict(norm=p.sum(),E=E,E_ring=E-N-2*Z.real,E_int=2*Z.real,N=N,Nmean=U,Nfl=N-U,
        J=-2*Z.imag,Jmean=-2*M.imag,Jfl=-2*(Z-M).imag,Zc_re=(Z-M).real,Zc_im=(Z-M).imag,
        I17=mutual(x),**{k+str(j):q[j] for k,q in [('ar',a.real),('ai',a.imag),('F',F)] for j in range(3)})
last=0
def step(X,h):
    global last
    y=X.copy(order='C')
    e=op(dims,2*y.shape[1],A.indptr,A.indices,A.data,y.view(float),h,36)
    assert 0<=e<1e-12,e
    last=max(last,e)
    return y

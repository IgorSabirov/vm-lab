import numpy as np
from numpy.linalg import eigh, eigvalsh
from collections import defaultdict

def classical_energy(bits,L,kappa):
    n0=n1=0
    for i in range(L):
        b0=(bits>>i)&1; b1=(bits>>((i+1)%L))&1; b2=(bits>>((i+2)%L))&1
        w0=b0!=b1; w1=b1!=b2
        n0 += (not w0) and (not w1)
        n1 += w0 and w1
    return (2*kappa-1)*n0+(2*kappa+1)*n1, n0, n1

def validate(L=8, kappa=1.04, h=1e-3):
    N=1<<L
    E=np.empty(N)
    pair=[]
    for y in range(N):
        e,n0,n1=classical_energy(y,L,kappa)
        E[y]=e
        if n0==1 and n1==1: pair.append(y)
    pair=np.array(pair)
    index={int(s):i for i,s in enumerate(pair)}
    n=len(pair)
    W=np.zeros((n,n))
    parents=defaultdict(list)
    denom={}
    e0=4*kappa
    for a,s in enumerate(pair):
        s=int(s)
        for b in range(L):
            t=s^(1<<b)
            if t in index:
                W[a,index[t]]+=1
            else:
                parents[t].append(a)
                denom[t]=e0-E[t]
    ev,U=eigh(W)
    ker=np.where(np.abs(ev)<1e-8)[0]
    Uk=U[:,ker]
    G=np.zeros((len(ker),len(ker)))
    for t,al in parents.items():
        cols=Uk[np.array(al),:].sum(axis=0)
        G += np.outer(cols,cols)/denom[t]
    g=eigvalsh(G)
    H=np.diag(E.copy())
    for y in range(N):
        for b in range(L):
            t=y^(1<<b)
            if t>y:
                H[y,t]-=h; H[t,y]-=h
    ee=eigvalsh(H)
    nz=np.min(np.abs(ev[np.abs(ev)>1e-8]))
    pred=np.sort(e0 + (h*h)*g)
    near=np.sort(ee[np.abs(ee-e0)<0.3*h*nz])
    print(f'L={L} h={h} kernel {len(ker)} near {len(near)} min|W| {nz:.4f}')
    print(f'  G in [{g.min():.4f},{g.max():.4f}] zeros {(np.abs(g)<1e-8).sum()}')
    if len(near)==len(pred):
        print(f'  max|exact-(4κ+h²G)| {np.max(np.abs(near-pred)):.3e}')
    else:
        print('  mismatch', len(near), len(pred))

validate(8, h=1e-3)
validate(8, h=2e-3)
validate(12, h=4e-4)

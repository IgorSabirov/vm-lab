"""Canonical Hermitian effective Hamiltonian through fourth order, for H=H0-hX."""
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.linalg import block_diag

OUT=Path(__file__).resolve().parent
p,q=26,25


def energy(x,L):
    def zz(distance):
        unequal=(x^(x>>distance))&((1<<(L-distance))-1)
        return L-distance-2*unequal.bit_count()
    return -q*zz(1)+p*zz(2)


def signature(y,L):
    w=(y^(y>>1))&((1<<(L-1))-1)
    return (((1<<(L-2))-1)&~(w|(w>>1))).bit_count(), (w&(w>>1)).bit_count(), (w&1)+((w>>(L-2))&1)


def levels(L):
    es=[-p*(L-6)-q,-p*(L-6)+q]
    states=[[],[]]
    for first in range(0,1<<L,1<<17):
        x=np.arange(first,min(1<<L,first+(1<<17)),dtype=np.int64)
        def zz(k):
            return L-k-2*np.bitwise_count((x^(x>>k))&((1<<(L-k))-1)).astype(int)
        e=-q*zz(1)+p*zz(2)
        for i,E in enumerate(es):
            states[i].extend(x[e==E].tolist())
    return [(E,sorted(st,key=lambda y:(signature(y,L)[:2]!=(1,1),y))) for E,st in zip(es,states)]


def adjacency(L,dest,src):
    where={y:i for i,y in enumerate(dest)}
    rr=[];cc=[]
    for i,x in enumerate(src):
        for b in range(L):
            j=where.get(x^(1<<b))
            if j is not None:
                rr.append(j);cc.append(i)
    return sparse.coo_matrix((-np.ones(len(rr)),(rr,cc)),shape=(len(dest),len(src))).tocsr()


def comm(X,Y):
    return X@Y-Y@X


def norms(M,cut):
    return np.linalg.norm(M[:cut,cut:].toarray(),'fro')


def evaluate(L,E,P):
    n=sum(signature(y,L)[:2]==(1,1) for y in P)
    pset=set(P)
    q1={y^(1<<b) for y in P for b in range(L)}-pset
    q2={y^(1<<b) for y in q1 for b in range(L)}-pset-q1
    Q=sorted(q1)+sorted(q2)
    A=adjacency(L,P,P)
    B=adjacency(L,Q,P)
    F=adjacency(L,Q,Q)
    R=sparse.diags([q/(E-energy(y,L)) for y in Q],format='csr')
    C1=R@B
    D2=B.T@C1
    C2=R@(F@C1-C1@A)
    D3=B.T@C2
    C3=R@(F@C2-C2@A-C1@D2)
    D4=B.T@C3
    G2=C1.T@C1
    G3=C1.T@C2+C2.T@C1
    K3=D3+comm(G2,A)/2
    K4=D4+(comm(G2,D2)+comm(G3,A))/2
    q3=C1.T@F@C1
    temp=F@C1
    q4=temp.T@R@temp
    kernels=[]
    for mat in [A[:n,:n],A[n:,n:]]:
        w,V=np.linalg.eigh(mat.toarray())
        kernels.append(V[:,abs(w)<1e-9])
    Z=block_diag(*kernels);k=kernels[0].shape[1]
    coefficients=[A,D2,K3,K4]
    for M in coefficients:
        assert np.max(abs((M-M.T).data),initial=0)<1e-9
    for name,M in [('Q3',q3),('K3',K3),('Q4',q4),('K4',K4)]:
        cross=M[:n,n:].toarray()
        reduced=Z[:,:k].T@(M@Z[:,k:])
        print(name,'norm=',np.linalg.norm(cross),'nonzero',sum((abs(cross)>1e-7).ravel()),'max',np.max(abs(cross)), 'kernel=',np.linalg.norm(reduced))
    return coefficients, q3,q4, Q, R, B,F, Z,k


if __name__=='__main__':
    import sys
    for L in map(int,sys.argv[1:] or [8,12]):
        for E,P in levels(L):
            print('L',L,'E',E/q,'size',len(P),flush=True);evaluate(L,E,P)

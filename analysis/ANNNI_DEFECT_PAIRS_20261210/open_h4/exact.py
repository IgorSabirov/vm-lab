"""Exact rational checks of cross-class cancellation at orders 2, 3 and projected 4."""
from collections import defaultdict
from math import lcm
import sympy as sp
from orders import levels, energy, signature


def add_outer(dst,left,right,mult):
    for i,x in left.items():
        for j,y in right.items():
            dst[i,j]+=mult*x*y


def mat(n,m,entries):
    return sp.SparseMatrix(n,m,{ij:a for ij,a in entries.items() if a})


def check(L,E,P):
    n=sum(signature(x,L)[:2]==(1,1) for x in P);N=len(P);s=N-n
    pos={v:i for i,v in enumerate(P)}
    first=defaultdict(dict); ins={}
    for i,y in enumerate(P):
        for bit in range(L):
            z=y^(1<<bit)
            if z in pos:
                ins[pos[z],i]=-1
            else:
                first[z][i]=1
    A=mat(N,N,ins)
    assert not A[:n,n:].nnz()
    # Only common midpoints can contribute to a cross element of four direct flips.
    mids=[]
    for ia,ib in ((0,n),(n,N)):
        starts=[y for y,par in first.items() if any(ia<=i<ib for i in par)]
        mids.append({y^(1<<b) for y in starts for b in range(L)}-pos.keys())
    candidates=mids[0]&mids[1]
    den={y:E-energy(y,L) for y in first.keys() | candidates}
    scale=lcm(*[abs(a) for a in set(den.values())])
    r={y:scale//d for y,d in den.items()}  # physical R = (25/scale)*r
    D=defaultdict(int);G=defaultdict(int)
    for y,par in first.items():
        add_outer(D,par,par,r[y]);add_outer(G,par,par,r[y]**2)
    d=mat(N,N,D);g=mat(N,N,G)
    assert not d[:n,n:].nnz()
    j3=defaultdict(int);j4=defaultdict(int)
    for t in candidates | first.keys():
        left=defaultdict(int);right=defaultdict(int)
        for bit in range(L):
            y=t^(1<<bit)
            for i in first.get(y,{}):
                if i<n:left[i]+=r[y]
                else:right[i-n]+=r[y]
        if t in candidates: add_outer(j4,left,right,r[t])
        if t in first:
            add_outer(j3,{i:1 for i in first[t] if i<n},right,-r[t])
    two_k3=2*mat(n,s,j3)-(g@A+A@g)[:n,n:]
    assert not two_k3.nnz()
    # The other fourth-order terms have A or A^2 on an outside leg.
    unprojected=2*mat(n,s,j4)-(g@d+d@g)[:n,n:]
    za=sp.Matrix.hstack(*A[:n,:n].nullspace())
    zb=sp.Matrix.hstack(*A[n:,n:].nullspace())
    reduced=za.T@unprojected@zb
    rank=reduced.rank()
    assert (rank>0)==(L==8)
    print(L,E,'third_exact_nnz',two_k3.nnz(),'projected_fourth_rank',rank,flush=True)
    return rank

if __name__=='__main__':
    for L in (8,12,16,20,24):
        for E,P in levels(L):
            check(L,E,P)

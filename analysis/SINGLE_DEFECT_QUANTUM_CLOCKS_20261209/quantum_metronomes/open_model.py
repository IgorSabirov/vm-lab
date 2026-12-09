"""Corrected invariant integer-excitation representation of the Lindbladian."""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

def build(levels, common):
    a=sparse.diags(np.sqrt(np.arange(1,levels)),1,dtype=complex,format="csr")
    ident=sparse.eye(levels,dtype=complex,format="csr")
    A=sparse.kron(a,ident,format="csr");B=sparse.kron(ident,a,format="csr")
    nA=A.getH()@A;nB=B.getH()@B
    dim=levels**2;eye=sparse.eye(dim,format="csr")
    H=.2*(nA-nB)
    L=-1j*(sparse.kron(eye,H)-sparse.kron(H.T,eye))
    for op,rate in [(A.getH(),1.),(B.getH(),1.),(A@A,1.),(B@B,1.),(A-B,common)]:
        Q=op.getH()@op
        L=L+rate*(sparse.kron(op.conj(),op)-.5*sparse.kron(eye,Q)-.5*sparse.kron(Q.T,eye))
    # Global phase invariance leaves rho block-diagonal in total excitation.
    # The local phase kick also preserves these blocks.
    q=np.add.outer(np.arange(levels),np.arange(levels)).ravel()
    idx=np.flatnonzero((q[:,None]==q[None,:]).ravel(order="F"))
    full=L.tocsc()
    L=full[idx][:,idx].tocsc()
    outside=np.flatnonzero((q[:,None]!=q[None,:]).ravel(order="F"))
    leakage=full[outside][:,idx]
    assert leakage.nnz==0 or np.max(np.abs(leakage.data))<1e-14
    assert len(idx)==sum(np.count_nonzero(q==k)**2 for k in np.unique(q))
    rows=idx % dim;cols=idx // dim
    trace=(rows==cols).astype(float)
    steady=L.tolil();steady[0,:]=trace
    rhs=np.zeros(len(idx),complex);rhs[0]=1
    v=spsolve(steady.tocsc(),rhs)
    rho=np.zeros((dim,dim),complex);rho[rows,cols]=v
    assert np.linalg.norm(full@rho.ravel(order="F"))<1e-10
    assert np.linalg.norm(L@v)<1e-10
    assert np.linalg.eigvalsh(rho).min()>-1e-10 and abs(trace@v-1)<1e-12
    number=nA.diagonal().real
    return L, rows, cols, v, number, (A.getH()@B).toarray()[cols,rows], q

"""Direct density-matrix check of the independent-marginal transfer at M=2."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.linalg import expm
from population import Population,embed
from pair import times,THETA

def reduce(rho,dims,kept):
    other=tuple(i for i in range(len(dims)) if i not in kept)
    order=tuple(kept)+other
    dk=int(np.prod([dims[i] for i in kept]));dn=rho.shape[0]//dk
    r=rho.reshape((*dims,*dims)).transpose(order+tuple(i+len(dims) for i in order))
    return np.einsum('arbr->ab',r.reshape(dk,dn,dk,dn))

def main():
    M=2
    p=Population(M,1,extra=M)
    dims=p.dims;d=int(np.prod(dims))
    U=expm(p.gen.toarray());tau=times()[1]+2
    Ut=expm(p.gen.toarray()*tau)
    c=Ut@p.psi0;s=Ut@(p.psi0*np.exp(-1j*THETA*p.nA))
    rc=np.outer(c,c.conj());rs=np.outer(s,s.conj())
    rcB=reduce(rc,dims,(1,));rsB=reduce(rs,dims,(1,));rsAb=reduce(rs,dims,(0,3))
    index=np.arange(d).reshape(dims).transpose(0,3,1,2).ravel().argsort()
    rows=list(csv.DictReader(open('local_carriers.csv')))
    errors=[]
    for k in range(3):
        bs=[rsB if i<k else rcB for i in range(M)]
        state=np.kron(rsAb,np.kron(*bs))[np.ix_(index,index)]
        rho=U@state@U.conj().T
        moments=[]
        for eps in (-1e-4,1e-4):
            ph=np.exp(-1j*eps*p.nA)
            v=U@(ph[:,None]*rho*ph.conj()[None,:])@U.conj().T
            moments.append(np.trace(p.A@v))
        predicted=np.angle(moments[1]/moments[0])/2e-4
        reference=next(float(r['chi_AA']) for r in rows if int(r['M'])==M and int(r['k'])==k and float(r['lag'])==1.)
        errors.append(abs(predicted-reference))
    assert max(errors)<2e-6
    Path('local_validation.json').write_text(json.dumps(dict(max_error=max(errors)),indent=2))
if __name__=='__main__':main()

"""Independent evolution in the unreduced density matrix for a five-level cutoff."""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from open_model import build
from scipy.sparse.linalg import expm_multiply
def main():
    n=5;G=4.;dim=n*n
    L,rows,cols,v,num,_,q=build(n,G)
    # Both quanta and rotations are exact integer labels.
    num=np.repeat(np.arange(n),n)
    kicked=v*np.exp(-1j*np.pi/3*(num[rows]-num[cols]))
    full=np.zeros((dim,dim),complex);full[rows,cols]=kicked
    a=np.diag(np.sqrt(np.arange(1,n)),1)
    A=np.kron(a,np.eye(n));B=np.kron(np.eye(n),a)
    N_A=A.T@A;N_B=B.T@B
    H=.2*(N_A-N_B)
    jumps=[A.T,B.T,A@A,B@B,np.sqrt(G)*(A-B)]
    p=[(x,x.T@x) for x in jumps]
    def rhs(t,x):
        r=x.reshape(dim,dim)
        out=-1j*(H@r-r@H)
        for j,jj in p:
            out+=j@r@j.T-.5*(jj@r+r@jj)
        return out.ravel()
    sol=solve_ivp(rhs,(0,1),full.ravel(),method='DOP853',rtol=3e-11,atol=2e-13)
    assert sol.success
    ref=expm_multiply(L,kicked);r=np.zeros_like(full);r[rows,cols]=ref
    err=float(np.linalg.norm(sol.y[:,-1].reshape(dim,dim)-r))
    assert err<1e-10
    qbad=(N_A+N_B).diagonal()
    sizes={}
    for nloc in [5,7,9,11,13]:
        s=np.diag(np.sqrt(np.arange(1,nloc)),1);bad=np.diag(s.T@s)
        nq=np.add.outer(bad,bad).ravel()
        true=np.add.outer(np.arange(nloc),np.arange(nloc)).ravel()
        sizes[nloc]=[int(np.count_nonzero(nq[:,None]==nq[None,:])),int(np.count_nonzero(true[:,None]==true[None,:]))]
    p=Path('validation.json');p.write_text(json.dumps(dict(unreduced_density_error=err,block_sizes_old_new=sizes),indent=2))
    print(err,sizes)
if __name__=='__main__':main()

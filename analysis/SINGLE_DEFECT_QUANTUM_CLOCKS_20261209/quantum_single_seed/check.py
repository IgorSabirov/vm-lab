"""Independent direct-spin Hilbert-space check, with an explicit reduced-density swap."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply
from scipy.optimize import brentq
from population import embed
from pair import times,THETA, susceptibility
from clocks import Clocks
from closed_future import phase_pair_seed,marker_state,unitary,push

def direct(M,k,tau,lag):
    dims=(2,)*(M+1)+(2*M+2,)
    dim=int(np.prod(dims))
    lowering=np.array([[0.,1.],[0.,0.]])
    ops=[embed(lowering,i,dims) for i in range(M+1)]
    bus=embed(sparse.diags(np.sqrt(np.arange(1,dims[-1])),1),M+1,dims)
    ns=np.indices(dims).reshape(M+2,-1)
    term=sum(ops).getH()@bus
    gen=-1j*(sparse.diags(.2*(ns[0]-ns[1:-1].sum(axis=0)))+np.sqrt(2/(M+1))*(term+term.getH()))
    init=np.kron(np.ones(2**(M+1))/np.sqrt(2**(M+1)),np.eye(dims[-1])[0])
    clean,seed=expm_multiply(tau*gen,np.column_stack((init,init*np.exp(-1j*THETA*ns[0])))).T
    # Trace out complementary qubits by matrix multiplication, form product explicitly.
    order=list(range(1,k+1))+[0]+list(range(k+1,len(dims)))
    def split(v): return v.reshape(dims).transpose(order).reshape(2**k,-1)
    reduced=split(seed).T@split(seed).conj()
    # Compute desired expectation in the Heisenberg picture, without factoring rho as kets.
    eye=np.eye(dim,dtype='complex128')
    u=expm_multiply(gen,eye)
    pre=expm_multiply(lag*gen,eye)
    observed=u.conj().T@ops[0]@u
    fd=1e-4
    result=[]
    for source in (clean,seed):
        left=split(source)@split(source).conj().T
        product=np.kron(left,reduced)
        perm=np.arange(dim).reshape(dims).transpose(order).ravel()
        inverse=np.argsort(perm)
        rho=product[np.ix_(inverse,inverse)]
        rho=pre@rho@pre.conj().T
        z=[]
        for eps in (-fd,fd):
            phase=np.exp(-1j*eps*ns[0])
            z.append(np.einsum('ij,ji->',observed,phase[:,None]*rho*phase[None,:].conj()))
        result.append(np.angle(z[1]/z[0])/(2*fd))
    return result

def main():
    rows=list(csv.DictReader(open('return_test.csv')))
    errors=[]
    for M,k in [(2,1),(4,2)]:
        for lag in (.5,1.):
            pred=direct(M,k,times()[1]+2,lag)
            ref=[float(r['chi_AA']) for r in rows if int(r['M'])==M and int(r['k'])==k and float(r['lag'])==lag]
            assert len(ref)==2
            errors.extend(abs(np.array(ref)-pred))
    assert max(errors)<2e-6
    m=Clocks(levels=5);q=np.indices((2,2,5)).sum(axis=0).ravel()
    rho=marker_state(m,q,np.kron(phase_pair_seed(2),np.eye(5)),'internal_marker')
    seed=push(np.diag(np.exp(-1j*THETA*m.nA.diagonal())),rho)
    U=unitary(m,1.)
    W=U.conj().T@m.lowerB@U
    def at(x,t):return susceptibility(push(unitary(m,t),x),W,m.nA)
    roots=[brentq(lambda t: at(x,t)[0],1.1,1.45) for x in [rho,seed]]
    out=dict(max_full_spin_swap_finite_difference_error=max(errors),endpoints_of_opposite_signed_response=roots,
             t125_clean=at(rho,1.25),t125_single_defect=at(seed,1.25))
    Path('validation.json').write_text(json.dumps(out,indent=2))
    print(out)
if __name__=='__main__':main()

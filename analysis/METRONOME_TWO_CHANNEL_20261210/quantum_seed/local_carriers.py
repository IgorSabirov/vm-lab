"""Constant receiver and constant correlation erasure at every carrier count."""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply
from population import Population,embed
from pair import times
from closed_future import save

def run(M,tau,lags):
    pop=Population(M,1,extra=M)
    c,s=pop.states(tau).T
    def kept(v,order,count):
        shape=tuple(pop.dims[i] for i in order[:count])
        a=v.reshape(pop.dims).transpose(order).reshape(np.prod(shape),-1)
        return a@a.conj().T
    donor=kept(s,(1,0,2,3),1);clean=kept(c,(1,0,2,3),1)
    receiver=kept(s,(0,3,1,2),2)
    states=[]
    for k in range(M+1):
        x=np.ones((1,1))
        for j in range(M):x=np.kron(x,donor if j<k else clean)
        states.append(x)
    db=2**M; nb=pop.dims[-1]
    dims=(2,)*(M+1)+(nb,)
    ops=[embed(np.array([[0.,1.],[0.,0.]]),i,dims) for i in range(M+1)]
    bus=embed(sparse.diags(np.sqrt(np.arange(1,nb)),1),M+1,dims)
    ns=np.indices(dims).reshape(M+2,-1)
    term=sum(ops).getH()@bus
    gen=(-1j*(sparse.diags(.2*(ns[0]-ns[1:-1].sum(axis=0)))+np.sqrt(2/(M+1))*(term+term.getH()))).tocsr()
    obs=ops[0]
    eig,V=np.linalg.eigh(receiver)
    effects={lag:[np.zeros((db,db),complex),np.zeros((db,db),complex)] for lag in lags}
    # Trace the evolved observable against the fixed A+bus marginal first.
    for w,v in zip(eig,V.T):
        if w<1e-12:continue
        x=np.einsum('an,ij->ainj',v.reshape(2,nb),np.eye(db)).reshape(-1,db)
        for lag,(z,dz) in effects.items():
            pre=expm_multiply(lag*gen,x) if lag else x
            y=expm_multiply(gen,np.column_stack((pre,-1j*ns[0,:,None]*pre)))
            base,der=y[:,:db],y[:,db:]
            z+=w*(base.conj().T@(obs@base))
            dz+=w*(der.conj().T@(obs@base)+base.conj().T@(obs@der))
    rows=[]
    for lag,(z,dz) in effects.items():
        for k,sigma in enumerate(states):
            a=np.einsum('ij,ji->',z,sigma)
            b=np.einsum('ij,ji->',dz,sigma)
            rows.append(dict(M=M,k=k,tau=tau,lag=lag,chi_AA=float((b/a).imag),contrast=2*abs(a)))
    return rows
if __name__=='__main__':
    rows=[]
    for M in (2,4,6):
        rows+=run(M,times()[1]+2,(0.,.5,1.,2.))
    save('local_carriers.csv',rows)

"""Single-seed collective test and causal transfer of initially unperturbed followers."""
import json
from pathlib import Path
from math import comb
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply
from pair import THETA, times
from closed_future import save

def embed(op,where,dims):
    out=sparse.csr_matrix([[1.]])
    for j,d in enumerate(dims):
        out=sparse.kron(out,op if j==where else sparse.eye(d),format='csr')
    return out

def lowering(n):
    if n==0: return sparse.csr_matrix((1,1))
    j=np.arange(1,n+1)
    return sparse.diags(np.sqrt(j*(n-j+1)),1,shape=(n+1,n+1),format='csr')

def coherent(n):
    return np.sqrt([comb(n,j)/2**n for j in range(n+1)])

class Population:
    def __init__(self,M,k,law='fixed_collective',extra=0):
        self.M=M;self.k=k;self.dims=(2,k+1,M-k+1,M+2+extra)
        A,K,R=[embed(lowering(n),j,self.dims) for j,n in enumerate([1,k,M-k])]
        self.b=embed(sparse.diags(np.sqrt(np.arange(1,self.dims[-1])),1),3,self.dims)
        self.A=A;self.K=K;self.R=R
        numbers=np.indices(self.dims).reshape(4,-1)
        self.nA,self.nK=numbers[:2]
        g=np.sqrt(2/(M+1)) if law=='fixed_collective' else 1.
        coupling=(A+K+R).getH() @ self.b
        H=sparse.diags(.2*(self.nA-numbers[1]-numbers[2]))+g*(coupling+coupling.getH())
        self.gen=(-1j*H).tocsr()
        self.trace=self.gen.diagonal().sum()
        self.psi0=np.kron(np.kron(np.kron(coherent(1),coherent(k)),coherent(M-k)),np.eye(self.dims[-1])[0])

    def states(self,t):
        start=np.column_stack((self.psi0,self.psi0*np.exp(-1j*THETA*self.nA)))
        return self.step(start,t)

    def step(self,V,t):
        return V if t==0 else expm_multiply(t*self.gen,V,traceA=t*self.trace)

    @staticmethod
    def moment(V,op):
        return np.vdot(V,op@V)

    def probes(self,V,number,read):
        if V.ndim==1: V=V[:,None]
        cols=V.shape[1]
        z=self.step(np.column_stack((V,-1j*number[:,None]*V)),1.)
        base,tangent=z[:,:cols],z[:,cols:]
        out={}
        for name,op in read.items():
            moment=self.moment(base,op)
            derivative=np.vdot(tangent,op@base)+np.vdot(base,op@tangent)
            out['chi_'+name]=float((derivative/moment).imag)
            out['abs_z_'+name]=float(abs(moment))
        return out

    def swap_sources(self,clean,donor):
        # Tensor factors: A, k followers, rest of followers, bus.
        def mat(v): return np.moveaxis(v.reshape(self.dims),1,0).reshape(self.k+1,-1)
        V=mat(clean); W=mat(donor)
        left,sl,_=np.linalg.svd(W,full_matrices=False)
        _,sr,right=np.linalg.svd(V,full_matrices=False)
        left=left[:,sl>1e-12]*sl[sl>1e-12];right=right[sr>1e-12].T*sr[sr>1e-12]
        # Product of the donor subset marginal and the clean recipient complement marginal.
        x=np.einsum('ka,rb->krab',left,right)
        d=self.dims
        x=x.reshape(d[1],d[0],d[2],d[3],-1).swapaxes(0,1).reshape(np.prod(d),-1)
        assert abs(np.linalg.norm(x)**2-1)<1e-10
        return x

def native():
    rows=[]
    for law in ['fixed_collective','fixed_individual']:
        for M in [1,2,4,6,8,16]:
            pop=Population(M,1,law)
            ts=[*times(),*[times()[1]+d for d in (.5,1.,2.)]]
            for t in ts:
                for label,V in zip(('clean','seed'),pop.states(t).T):
                    a=pop.probes(V,pop.nA,{'AA':pop.A,'BA':pop.K,'busA':pop.b})
                    b=pop.probes(V,pop.nK,{'BB':pop.K,'AB':pop.A})
                    rows.append(dict(law=law,M=M,t=t,case=label,**a,**b))
    save('native_group.csv',rows)

def transfer():
    # Donor contains just ONE original pulse; only originally clean followers are transferred.
    rows=[]; tau=times()[1]
    for M in [2,4,6]:
        for k in range(M+1):
            pop=Population(M,k,extra=M)
            clean,donor=pop.states(tau).T
            for label,source in [('clean',clean),('seed',donor)]:
                V=pop.swap_sources(clean,source)
                for lag in (0.,.5,1.,2.):
                    result=pop.probes(pop.step(V,lag),pop.nA,{'AA':pop.A,'busA':pop.b})
                    rows.append(dict(M=M,k=k,t_donor=tau,lag=lag,donor=label,**result))
    save('transfer.csv',rows)

if __name__=='__main__':
    native();transfer()

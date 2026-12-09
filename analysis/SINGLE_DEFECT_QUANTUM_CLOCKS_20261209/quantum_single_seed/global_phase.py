"""Unconditional global phase readout with the same covariant detector as the endpoint test."""
import csv
import numpy as np
from pair import times, THETA, susceptibility
from clocks import Clocks
from closed_future import marker_state,phase_pair_seed,triad_seed,unitary,push,save
from population import Population,embed
from scipy import sparse

def run():
    m=Clocks(levels=5); inds=np.indices((2,2,5)).reshape(3,-1);q=inds.sum(axis=0)
    rho=marker_state(m,q,np.kron(phase_pair_seed(2),np.eye(5)),'internal_marker')
    seed=triad_seed(inds,768)
    # Integral of exp(i Phi)M_Phi over the full circle.
    O=seed*(q[:,None]-q[None,:]==-1)
    u=unitary(m,1);W=u.conj().T@O@u
    rows=[]
    for angle in (0,THETA,-THETA):
        start=push(np.diag(np.exp(-1j*angle*m.nA.diagonal())),rho)
        for t in [0,1.25,*times()]:
            chi,twice_amp=susceptibility(push(unitary(m,t),start),W,m.nA)
            rows.append(dict(angle=round(np.rad2deg(angle)),t=t,chi_global=chi,abs_first_harmonic=twice_amp/2))
    save('global_pair.csv',rows)
    rows=[]
    for M in (2,4,6,8,16):
        p=Population(M,1);sb=embed(sparse.diags(np.ones(p.dims[-1]-1),1),3,p.dims)
        collective=(p.A+p.K+p.R+sb)/(M+2)
        for t in [*times(),times()[1]+2,times()[1]+4]:
            for case,v in zip(('clean','seed'),p.states(t).T):
                out=p.probes(v,p.nA,{'collective':collective,'bus':p.b})
                rows.append(dict(M=M,t=t,case=case,**out))
    save('global_group.csv',rows)
if __name__=='__main__':run()

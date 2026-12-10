"""Can initially unperturbed followers feed an acquired advantage back to original A?"""
import numpy as np
from population import Population
from pair import times
from closed_future import save

def run():
    rows=[];tau=times()[1]+2.
    for M in (2,4,6,8):
        for k in range(M+1):
            pop=Population(M,k,extra=M)
            clean,seeded=pop.states(tau).T
            # Identical defect-bearing receiver A and bus in BOTH diagnostic arms.
            for label,source in [('clean',clean),('seed',seeded)]:
                V=pop.swap_sources(seeded,source)
                for lag in (0.,.5,1.,2.):
                    result=pop.probes(pop.step(V,lag),pop.nA,{'AA':pop.A,'busA':pop.b})
                    rows.append(dict(M=M,k=k,t_donor=tau,lag=lag,donor=label,**result))
    save('return_test.csv',rows)
    native=[]
    for M in (2,4,6,8,16):
        pop=Population(M,1)
        for lag in (0,.25,.5,.75,1.,1.25,1.5,1.75,2.,3.,4.):
            for label,V in zip(('clean','seed'),pop.states(tau+lag).T):
                native.append(dict(M=M,tau=tau,lag=lag,case=label,
                             **pop.probes(V,pop.nA,{'AA':pop.A,'BA':pop.K,'busA':pop.b}),
                             **pop.probes(V,pop.nK,{'BB':pop.K})))
    save('native_return.csv',native)
if __name__=='__main__': run()

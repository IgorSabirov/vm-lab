"""Measure the 14 other sites in X. All records enter the deterministic average."""
from itertools import combinations
import numpy as np
from state import L,labels,load
from audit import save

def hadamard(data):
    a=np.array(data,copy=True)
    for i in range(L):
        half=1<<i
        b=a.reshape(-1,2*half)
        left=b[:,:half].copy()
        b[:,:half]+=b[:,half:]
        b[:,half:]=left-b[:,half:]
    return a

def run():
    U,E,amp,mod,_,_=load()
    period=2*np.pi/(E[3]-E[0])
    X=np.column_stack([hadamard(v)/2**(L/2) for v in U.T])
    parity=np.array([i.bit_count()%2 for i in range(len(labels))]);assert np.max(abs(X[parity==0]))<1e-10
    pairs=list(combinations(range(L),2))
    masks=np.array([(1<<i)|(1<<j) for i,j in pairs])
    times=np.linspace(0,4*period,513)
    means=[]; bytime=[]
    for step,t in enumerate(times):
        psi=X@(amp*np.exp(-1j*(E-E[0])*t))
        u=abs(psi)
        # XOR autocorrelation of the magnitudes, exactly 2 sum_m |a_m b_m|.
        cc=hadamard(hadamard(u)**2)[masks]/len(u)
        if step==0:
            checks=[0,7,len(pairs)-1]
            assert max(abs(cc[s]-u@u[labels^masks[s]]) for s in checks)<1e-10
            assert np.max(abs(cc))<1+1e-10
        means.append(cc)
        bytime.append(dict(t_T=t/period,min_C=min(cc),max_C=max(cc),
                           opposite_0_8=cc[pairs.index((0,8))]))
    means=np.array(means)
    sig=np.sqrt(abs(amp)**2@(E-(abs(amp)**2@E))**2)
    loss=sig*(times[1]-times[0])
    # Z dephasing the two branches relative to one another keeps the pair
    # distance expectation constant by translation symmetry of D and Pi.
    pp=mod.pair[mod.orbit];dd=mod.d[mod.orbit]
    A=U[:,:3]@amp[:3];B=U[:,3:]@amp[3:]
    probs=abs(A)**2+abs(B)**2
    mixd=probs@dd/(probs@pp)
    save('assistance_time.csv',bytime)
    save('assistance_pairs.csv',[dict(i=i,j=j,C0=means[0,n],min_mesh=min(means[:,n]),max_mesh=max(means[:,n]))
                                for n,(i,j) in enumerate(pairs)])
    low=np.min(means)-loss
    assert low>0
    save('assistance_summary.csv',[dict(sigma_E=sig,grid_min=np.min(means),grid_max=np.max(means),
                            lower=low,CHSH_assisted_lower=2*np.hypot(1,low),mix_d=mixd)])
    print('assistance',np.min(means),np.max(means),low,'assisted Bell',2*np.hypot(1,low),
          '0,8',bytime[0]['opposite_0_8'],'mixed distance',mixd)
if __name__=='__main__':run()

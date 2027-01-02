"""Continuous-time PPT certificate for all pairs. Test also limited block strings."""
import numpy as np
from state import L,labels,z,load
from audit import save,reduce

def run():
    U,E,amp,mod,_,_=load()
    period=2*np.pi/(E[3]-E[0])
    times=np.linspace(0,4*period,2049)
    k=2*np.pi*np.array([6,7,8]*2)/L
    wt=amp*np.exp(-1j*times[:,None]*(E-E.min()))
    rays=wt.conj()[:,:,None]*wt[:,None,:]
    minpt=np.ones(len(times)); summaries=[]
    # Translation maps all pairs to (0,r), r<=8, with a known phase on each mode.
    for r in range(1,9):
        env=labels[(labels & (1|(1<<r)))==0]
        V=[U[env+((i>>1)&1)+((i&1)<<r)] for i in range(4)]
        O=np.array([[b.conj().T@a for b in V] for a in V])
        for offset in range(8 if r==8 else L):
            phases=np.exp(1j*offset*(k[None,:]-k[:,None]))
            rho=(rays.reshape(-1,36)@(O*phases).reshape(16,36).T).reshape(-1,4,4)
            assert np.max(abs(rho[0]-reduce(U@amp,[offset,(offset+r)%L])))<1e-10
            pt=rho.reshape(-1,2,2,2,2).transpose(0,1,4,3,2).reshape(-1,4,4)
            low=np.linalg.eigvalsh(pt)[:,0]
            minpt=np.minimum(minpt,low)
    variance=abs(amp)**2@(E-(abs(amp)**2@E))**2
    loss=np.sqrt(variance)*(times[1]-times[0])
    assert min(minpt)-loss>0
    save('ppt_continuous.csv',[dict(t_T=t/period,min_PT=v) for t,v in zip(times,minpt)])
    save('ppt_margin.csv',[dict(grid_min=min(minpt),loss=loss,lower=min(minpt)-loss,n_times=len(times),n_pairs=120)])
    print('PPT margin',min(minpt),loss,min(minpt)-loss)
    # Adjacent blocks [-s,0),[0,s). Drop all exterior sites for s<8.
    # X products flip the spins in the two blocks; a central bond of length
    # two supplies the anti-commuting Z observable in each half.
    cmat=U.conj().T@((z[:,L-1]*z[:,1])[:,None]*U)
    for s in range(2,9):
        mask=sum(1<<(j%L) for j in range(-s,s))
        xmat=U.conj().T@U[labels^mask]
        low,hi=4.,0.
        for center in range(L):
            phase=np.exp(1j*center*(k[None,:]-k[:,None]))
            grams=rays.reshape(-1,36)
            x=(grams@(phase*xmat).ravel()).real
            c=(grams@(phase*cmat).ravel()).real
            score=2*np.hypot(x,c)
            low=min(low,min(score));hi=max(hi,max(score))
        summaries.append(dict(sites_each=s,CHSH_min=low,CHSH_max=hi))
    save('block_sizes.csv',summaries)
    print(summaries)
if __name__=='__main__':run()

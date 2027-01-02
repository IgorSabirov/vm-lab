"""Remote response to an X pulse. Keep the same initial entangled state in both controls."""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply
from state import L,labels,z,load
from audit import save

def run():
    U,E,amp,mod,k,h=load()
    psi=U@amp
    # A finite local flip. No result or measurement record is transmitted.
    source=6; states=np.column_stack([psi,psi[labels^(1<<source)]])
    targets=[(8,9),(9,10),(10,11),(12,13)]
    ZZ=np.column_stack([z[:,i]*z[:,j] for i,j in targets])
    xfield=sparse.coo_matrix((np.full(len(labels)*L,-h),
                     (np.tile(labels,L),np.concatenate([labels^(1<<j) for j in range(L)]))),
                     shape=(len(labels),len(labels))).tocsr()
    rows=[]
    for cut in (False,True):
        diag=np.zeros(len(labels))
        for i in range(L):
            for r,J in [(1,-1.),(2,k)]:
                j=(i+r)%L
                if not cut or (i<8)==(j<8):
                    diag+=J*z[:,i]*z[:,j]
        ham=-1j*(xfield+sparse.diags(diag))
        current=states.copy()
        for step in range(13):
            time=step*.5
            probs=abs(current)**2
            assert np.max(abs(probs.sum(0)-1))<2e-10
            if not cut:
                ref=U@(amp*np.exp(-1j*E*time))
                assert 1-abs(np.vdot(ref,current[:,0]))<2e-10
            delta=(probs[:,1]-probs[:,0])@ZZ
            rows.extend(dict(cut=int(cut),t=time,j=i,ell=j,delta=val)
                        for (i,j),val in zip(targets,delta))
            if step<12: current=expm_multiply(.5*ham,current,traceA=0)
        print('cut',cut,'at t6',delta,flush=True)
    save('response.csv',rows)
if __name__=='__main__':run()

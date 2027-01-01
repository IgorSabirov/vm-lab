"""Numerical coefficient check by projecting the ladder directly, separate from the force calculation."""
import numpy as np,sys,math,json
from pathlib import Path
sys.path.insert(0,'inputs/Q7_Tick/src')
from evolution import build
dst=Path(sys.argv[1])
D=json.load(open(dst/'mean.json'))
A,_,v,d,(_,geo,load,fo,n)=build(6,2,True)
ids=np.flatnonzero((load[:,0]**2).sum(1)<1e-20)
x=np.eye(5);V=np.zeros((A.shape[0],5),complex);V[ids*d]=x
C=[V]
for j in range(1,6):C.append(-1j*(A@C[-1])/j)
P=np.array([1,1,2,1,2])/7
sums=[];err=0.
for k in range(1,6):
    a=[]
    for q,f in fo:
        ix=np.flatnonzero(q<d)
        mat=sum(np.einsum('gri,r,grj->ij',C[j].reshape(35,d,5)[:,ix].conj(),f[ix],C[k-j].reshape(35,d,5)[:,q[ix]]) for j in range(k+1))
        err=max(err,np.max(abs(mat-np.diag(mat.diagonal()))))
        a.append(P@mat.diagonal())
    sums.append(np.array(a))
target=np.array([25,-74,25])*(-1j/(28812*5))
err=max(err,abs(np.asarray(sums[:4])).max(),max(abs(sums[-1]-target)))
assert err<1e-13
print('Mean amplitudes by direct lowering',sums,'max discrepancy',err)
print('Energy coefficient',np.linalg.norm(sums[-1])**2)

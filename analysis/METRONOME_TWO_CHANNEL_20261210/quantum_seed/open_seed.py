"""Unconditional single defect in the original stationary dissipative medium."""
import json
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import expm_multiply
from scipy.linalg import eigvals
from open_future import generator,shift_marker
from closed_future import matrix_sqrt,save
from pair import THETA,times

def calc(n):
    L,steady,na,q,B=generator(n,4.)
    root=matrix_sqrt(shift_marker(n))
    initial=root@steady@root
    delta=na[:,None]-na[None,:]
    phase=np.exp(-1j*THETA*delta)
    rows=[]
    pack=np.column_stack([x.ravel(order='F') for x in (initial,phase*initial,phase*steady-steady)])
    def step(t,X):return expm_multiply(t*L,X)
    for t in [0.,.25,1.,*times(),4.,8.,16.]:
        states=step(t,pack)
        p=states[:,:2]
        d=-1j*delta.ravel(order='F')[:,None]*p
        final=step(1.,np.column_stack((p,d)))
        expectation=B.T.ravel(order='F')@final
        z=expectation[:2]
        chi=(expectation[2:]/z).imag
        diff=states[:,2].reshape((n*n,n*n),order='F')
        rows.append(dict(levels=n,t=t,chi_free=float(chi[0]),chi_D=float(chi[1]),
                         abs_z_free=abs(z[0]),abs_z_D=abs(z[1]),
                         trace_distance_unmarked=float(np.sum(abs(np.linalg.eigvalsh(diff)))/2)))
    info=dict(levels=n,smallest_steady_eigenvalue=float(np.linalg.eigvalsh(steady)[0]))
    if n==5:
        vals=eigvals(L.toarray())
        assert sum(abs(vals)<1e-8)==1 and max(vals.real)<1e-9
        info['gap']=-max(x.real for x in vals if abs(x)>1e-8)
        info['num_zero_eigenvalues']=1
    return rows,info
if __name__=='__main__':
    rows=[];info=[]
    for n in (5,7,9):
        r,i=calc(n);rows+=r;info.append(i)
    save('open_seed.csv',rows)
    Path('open_check.json').write_text(json.dumps(info,indent=2))

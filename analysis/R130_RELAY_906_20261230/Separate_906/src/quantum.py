"""Two local phase settings; closed and open Q7, dimensions and times dimensionless."""
import numpy as np
from itertools import combinations
from scipy import sparse as sp
from scipy.sparse.linalg import expm_multiply
from scipy.linalg import expm
from pathlib import Path
import csv
path=Path(__file__).resolve().parent
def board(L,s,J=1.,g=.5):
    S=list(combinations(range(1,8),3))
    hop=np.zeros((35,35)); F=[]
    for i,word in enumerate(S):
        F.append(sum(j-4 for j in word)/3.)
        for j in word:
            if j<7 and j+1 not in word:
                w=tuple(sorted(set(word)-{j}|{j+1}))
                hop[i,S.index(w)]=hop[S.index(w),i]=J
    b=sp.diags(np.sqrt(np.arange(1,L)),1,shape=(L,L))
    H=(sp.kron(hop,sp.eye(L))+sp.kron(sp.eye(35),sp.diags(np.arange(L,dtype=float)))+sp.kron(sp.diags(g*np.array(F)),b+b.T)).tocsr()
    # all sign pairs at once; columns 0 and 3, 1 and 2 differ by a global minus sign
    V=np.zeros((35*L,4),complex)
    V[S.index((1,3,5))*L]=np.array([1,1,-1,-1])/np.sqrt(2)
    V[S.index((3,5,7))*L]=np.array([1,-1,1,-1])/np.sqrt(2)
    Y=expm_multiply((-1j*s)*H,V)
    R=[]
    for y in Y.T:
        z=y.reshape(35,L)
        R.append(z.T@z.conj())
    assert max(np.max(abs(w-v)) for w,v in zip(R,R[::-1]))<1e-10
    assert max(abs(1-np.trace(w)) for w in R)<1e-9
    A,B=R[:2]
    p,q=A.diagonal().real,B.diagonal().real
    assert max(abs(np.trace(b@w)) for w in R)<1e-9
    return [L,s,J,g,p@np.arange(L),q@np.arange(L),p[1],q[1],abs(p-q).sum()/2,abs(np.linalg.eigvalsh(A-B)).sum()/2]
def sink(gamma,initial):
    H=np.eye(7,k=1)+np.eye(7,k=-1);K=np.diag([0]*6+[1])
    U=np.eye(7)
    G=(-1j*(np.kron(H,U)-np.kron(U,H))-np.diag((gamma*(1-U)).ravel())-
       (np.kron(K,U)+np.kron(U,K))) # kappa=2
    v=U[0]
    if initial=='endpoints':v=(U[0]+U[-1])/np.sqrt(2)
    w=v.copy();w[-1]*=-1
    Z=np.stack([np.outer(z,z).ravel() for z in [v,w]],axis=1)
    trace=U.ravel()
    tmean=(trace@np.linalg.solve(-G,Z)).real
    for s in [1.,2.,3.,4.,5.,6.,8.]:
        loss=(1-trace@expm(s*G)@Z).real
        yield [initial,gamma,s,*loss,*tmean]
if __name__=='__main__':
    with open(path/'Q7.csv','w') as f:
        out=csv.writer(f);out.writerow('L s J g n_same n_other P1_same P1_other TV D'.split())
        for s in (np.pi,4.24691002819,2*np.pi):
            for L in (20,32,48):
                row=board(L,s);out.writerow(row)
                if L==48:print(row,flush=True)
            for J,g in ((0.,.5),(1.,0.)):
                row=board(32,s,J,g);assert row[-1]<1.e-10;out.writerow(row)
    with open(path/'sink.csv','w') as f:
        out=csv.writer(f);out.writerow('input gamma s P_same P_other mean_same mean_other'.split())
        for initial in ('original','endpoints'):
            for gamma in (0.,1.):
                out.writerows(sink(gamma,initial))

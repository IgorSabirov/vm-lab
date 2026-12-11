"""Dense first threshold on the full ANNNI ring for the archived X_6 pulse."""
import csv
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.optimize import brentq
from state import L, labels, z, load

def run(mesh, order, cut, U, amp, k, h):
    src=6
    terms=[(8,9),(9,10),(10,11),(12,13)]
    ZZ=np.column_stack([z[:,i]*z[:,j] for i,j in terms])
    X=sparse.coo_matrix((np.full(len(labels)*L,-h),(np.tile(labels,L),
                         np.concatenate([labels^(1<<j) for j in range(L)]))),
                         shape=(len(labels),len(labels))).tocsr()
    diag=np.zeros(len(labels))
    for i in range(L):
        for d,J in ((1,-1.),(2,k)):
            j=(i+d)%L
            if not cut or (i<8)==(j<8):
                diag+=J*z[:,i]*z[:,j]
    H=X+sparse.diags(diag)
    psi=U@amp
    current=np.column_stack((psi,psi[labels^(1<<src)]))
    roots=np.full((3,4),np.nan)
    thresholds=(1e-5,1e-6,1e-7)
    event_rows=[]; maxnorm=0
    for panel in range(round(1.0/mesh)):
        left=panel*mesh
        # The Taylor polynomial in u=(t-left)/mesh gives the state and every ZZ response.
        pol=[current]
        for j in range(1,order+1):
            pol.append((-1j*mesh/j)*(H@pol[-1]))
        coeff=np.zeros((2*order+1,4))
        for branch,sign in ((0,-1),(1,1)):
            a=np.column_stack([p[:,branch] for p in pol])
            for target in range(4):
                gram=(a.conj().T@(ZZ[:,target,None]*a)).real
                vals=np.zeros(2*order+1)
                np.add.at(vals,np.add.outer(np.arange(order+1),np.arange(order+1)).ravel(),gram.ravel())
                coeff[:,target]+=sign*vals
        current=sum(pol); maxnorm=max(maxnorm, float(max(abs(np.sum(abs(current)**2,axis=0)-1))))
        u=np.linspace(0,1,101)
        delta=np.polynomial.polynomial.polyval(u,coeff).T
        for qi,q in enumerate(thresholds):
            for col in range(4):
                if np.isfinite(roots[qi,col]): continue
                hits=np.flatnonzero(abs(delta[:,col])>=q)
                if not hits.size: continue
                i=hits[0]; assert i>0
                root=brentq(lambda x: abs(np.polynomial.polynomial.polyval(x,coeff[:,col]))-q,u[i-1],u[i],xtol=5e-14)
                roots[qi,col]=left+mesh*root
    for qi,th in enumerate(thresholds):
        for j,(a,b) in enumerate(terms):
            time=roots[qi,j]; d=a-src
            event_rows.append(dict(cut=int(cut),mesh=mesh,order=order,threshold=th,distance=d,time=time,ratio=d/time,max_norm_error=maxnorm))
    return event_rows

if __name__=='__main__':
    U,E,amp,mod,k,h=load()
    rows=[]
    for mesh,order,cut in ((.1,24,False),(.05,19,False),(.1,24,True)):
        rows.extend(run(mesh,order,cut,U,amp,k,h))
    with Path(__file__).with_name('quantum_arrival.csv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)

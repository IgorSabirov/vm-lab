"""One phase defect: unconditional probes and its minimal invariant support."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from clocks import Clocks
from closed_future import marker_state, phase_pair_seed, unitary, save, push, expectation

THETA=-np.pi/6
def times():
    rows=list(csv.DictReader(open('signed_returns.csv')))
    return [float(r['g_t']) for r in rows if r['angle_deg']=='-30' and r['match'] in ('1','2')]
def support(a):
    lam,v=eigh((a+a.conj().T)/2)
    return v[:,lam>1e-10]@v[:,lam>1e-10].conj().T
def cyclic(m,rho):
    # Energy pinching, retaining all coherences inside degenerate eigenspaces.
    mask=abs(m.energy[:,None]-m.energy[None,:])<1e-10
    return support(m.U@((m.U.conj().T@rho@m.U)*mask)@m.U.conj().T)
def susceptibility(rho,W,n):
    base=expectation(W,rho)
    dz=expectation(W,-1j*(n@rho-rho@n))
    return float((dz/base).imag),float(2*abs(base))
def run():
    m=Clocks(levels=5)
    q=np.indices((2,2,5)).sum(axis=0).ravel()
    twirl=q[:,None]==q[None,:]
    pulse=np.diag(np.exp(-1j*THETA*m.nA.diagonal()))
    E=np.zeros_like(m.H)
    v=np.zeros(len(q));v[[10,5,1]]=[1,-1,-.2];v/=np.linalg.norm(v)
    E=np.outer(v,v)
    assert np.linalg.norm(m.H@v)<1e-12
    marker=np.kron(phase_pair_seed(2),np.eye(5))
    ref=np.outer(m.psi0,m.psi0.conj())*twirl
    D=push(pulse,ref)
    P0=cyclic(m,ref); PD=cyclic(m,D)
    assert np.linalg.norm(PD-P0-E)<1e-11
    results=dict(rank0=float(P0.trace().real),rankD=float(PD.trace().real),
                 p0=expectation(E,ref).real,pD=expectation(E,D).real,
                 analytic=(1-np.cos(THETA))/(2*(2+.2**2)))
    U=unitary(m,1)
    ops=[('BA',U.conj().T@m.lowerB@U,m.nA),('AA',U.conj().T@m.lowerA@U,m.nA),
         ('BB',U.conj().T@m.lowerB@U,m.nB),('AB',U.conj().T@m.lowerA@U,m.nB)]
    rows=[]
    for mode in ['environment_record','internal_marker']:
        rho=marker_state(m,q,marker,mode)
        results[mode+'_p0']=expectation(E,rho).real
        results[mode+'_pD']=expectation(E,push(pulse,rho)).real
        for angle in [0.,THETA,-THETA]:
            seed=push(np.diag(np.exp(-1j*angle*m.nA.diagonal())),rho)
            assert abs(expectation(E,seed).imag)<1e-13
            for t in [0,*times(),*np.linspace(0,12,481)]:
                s=push(unitary(m,t),seed)
                assert abs(expectation(E,s)-expectation(E,seed))<1e-11
                row=dict(marker=mode,theta_deg=round(np.rad2deg(angle)),t=t,p_new=expectation(E,s).real,nA=expectation(m.nA,s).real)
                for name,W,n in ops:
                    row['chi_'+name],row['contrast_'+name]=susceptibility(s,W,n)
                # Counterfactual nonselective dephasing between the new sector and complement.
                J=np.eye(len(q))-E
                dephased=E@s@E+J@s@J
                row['chi_BA_dephased']=susceptibility(dephased,ops[0][1],m.nA)[0]
                rows.append(row)
    save('pair.csv',rows)
    results['examples']=[r for r in rows if r['t'] in times() and r['theta_deg']<=0]
    print(json.dumps(results,indent=1))
    Path('support.json').write_text(json.dumps(results,indent=2))
if __name__=='__main__':run()

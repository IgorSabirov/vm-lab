"""Common-phase endpoints for the same driven, dissipative quantum clocks."""
import json
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply
from open_model import build
from closed_future import phase_pair_seed, matrix_sqrt, window, expectation, save


def generator(n, common):
    a=sparse.diags(np.sqrt(np.arange(1,n)),1,format='csr',dtype=complex)
    I=sparse.eye(n,format='csr'); J=sparse.eye(n*n,format='csr')
    A=sparse.kron(a,I,format='csr'); B=sparse.kron(I,a,format='csr')
    h=.2*(A.getH()@A-B.getH()@B)
    full=-1j*(sparse.kron(J,h)-sparse.kron(h.T,J))
    for op,rate in [(A.getH(),1.),(B.getH(),1.),(A@A,1.),(B@B,1.),(A-B,common)]:
        q=op.getH()@op
        full+=rate*(sparse.kron(op.conj(),op)-.5*sparse.kron(J,q)-.5*sparse.kron(q.T,J))
    L,rows,cols,v,number,_,charge=build(n,common)
    idx=rows+n*n*cols
    full=full.tocsr()
    different=full[idx][:,idx]-L
    assert np.max(np.abs(different.data),initial=0.)<1e-12
    rho=np.zeros((n*n,n*n),complex);rho[rows,cols]=v
    return full,rho,number,charge,B.toarray()


def shift_marker(n):
    # Gentle orientation record with a bounded first-harmonic detector.
    S=np.diag(np.ones(n-1),1)
    collective=(np.kron(S,np.eye(n))+np.kron(np.eye(n),S))/2
    return np.eye(n*n)+.8*(collective+collective.T)/2


def flow(L,rho,t):
    dim=rho.shape[0]
    return expm_multiply(t*L,rho.reshape(-1,order='F')).reshape((dim,dim),order='F')


def trial(n,common,Ts):
    L,steady,number,charge,B=generator(n,common)
    root=matrix_sqrt(shift_marker(n))
    marked=root@steady@root
    assert abs(np.trace(marked)-1)<1e-11
    terminal=window(phase_pair_seed(n),charge,np.pi/4)
    t_kick=.25
    prepared=flow(L,marked,t_kick)
    derivative=-1j*(number[:,None]-number[None,:])*prepared
    rho=flow(L,prepared,1.)
    drho=flow(L,derivative,1.)
    assert abs(rho.trace()-1)<1e-9 and abs(drho.trace())<1e-9
    free=(expectation(B,drho)/expectation(B,rho)).imag
    out=[]
    for T in Ts:
        E=flow(L.getH().tocsr(),terminal,T-t_kick-1)
        prob=expectation(E,rho).real
        z=(E@B+B@E)/2
        chi=(expectation(z,drho)/expectation(z,rho)).imag
        assert abs(prob-expectation(terminal,flow(L,rho,T-t_kick-1)))<1e-9
        out.append(dict(levels=n,Gamma=common,kappa1_T=T,kappa1_tkick=t_kick,
                        chi_free=float(free),chi_future=float(chi),pass_probability=float(prob),
                        first_harmonic_free=float(abs(expectation(B,rho))),
                        first_harmonic_future=float(abs(expectation(z,rho))/prob),
                        magnitude_change_pct=float(100*(abs(chi/free)-1)) if abs(free)>1e-10 else None))
    if n==7:
        eps=1e-4
        m=[]
        for angle in (-eps,eps):
            pulse=np.exp(-1j*angle*number)
            kicked=pulse[:,None]*prepared*pulse[None,:].conj()
            data=flow(L,kicked,1.)
            # Independent Schrödinger propagation of the unnormalised weak moment.
            insertion=(B@data+data@B)/2
            m.append(expectation(terminal,flow(L,insertion,Ts[-1]-t_kick-1)))
        assert abs(np.angle(m[1]/m[0])/(2*eps)-out[-1]['chi_future'])<1e-6
    # With a forgotten initial record the terminal event is proportional to I.
    blind=terminal*(charge[:,None]==charge[None,:])
    assert np.max(np.abs(blind-np.eye(n*n)/4))<1e-12
    return out


if __name__=='__main__':
    data=[]
    for n in (5,7,9,11,13):
        data+=trial(n,4.,(2.,3.,5.) if n<11 else (2.,3.,5.,8.))
    data+=trial(7,0.,(2.,3.))
    for T in (2.,3.,5.,8.):
        x=[r['chi_future'] for r in data if r['levels'] in (11,13) and r['kappa1_T']==T]
        assert len(x)==2 and abs(x[0]-x[1])<2e-6
    save('open_future.csv',data)
    print(json.dumps(data[-6:],indent=2))

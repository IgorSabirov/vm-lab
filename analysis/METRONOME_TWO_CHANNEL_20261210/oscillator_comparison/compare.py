"""Linear and spin controls for a local phase pulse, plus Eq. 1 of Li et al."""
import csv
from pathlib import Path
from itertools import product
import numpy as np
from scipy.linalg import eigh, expm
from scipy.optimize import brentq

OUT=Path(__file__).resolve().parent
I=np.eye(2); sm=np.array([[0.,1.],[0.,0.]])
occ=sm.T@sm
theta=-np.pi/6
def save(name, rows):
    with (OUT/name).open('w',newline='') as file:
        csvout=csv.DictWriter(file,rows[0].keys());csvout.writeheader();csvout.writerows(rows)
def propagation(H):
    e,V=eigh(H)
    return lambda t:(V*np.exp(-1j*t*e))@V.conj().T
def push(U,rho):return U@rho@U.conj().T
def signed(z,dz):
    return (dz/z).imag if abs(z)>1e-10 else np.nan
def build_closed():
    H=np.array([[.2,0,1],[0,-.2,1],[1,1,0]])
    linear=propagation(H)
    def classical(t,th,lag=1):
        s=linear(t)@(np.array([np.exp(-1j*th),1,0])/np.sqrt(2))
        U=linear(lag);z=(U@s)[1];cross=U[1,0]*s[0]
        return z,-1j*cross,lambda a:z+(np.exp(-1j*a)-1)*cross
    # The archived pair has a shared bosonic vacuum, two detuned spins and a
    # covariant initial phase label. Two excitations suffice; retain five levels.
    modes=5;b=np.diag(np.sqrt(np.arange(1,modes)),1); eye=np.eye(modes)
    lowerA=np.kron(np.kron(sm,I),eye);lowerB=np.kron(np.kron(I,sm),eye)
    na=lowerA.T@lowerA;nb=lowerB.T@lowerB
    V=(lowerA.T+lowerB.T)@np.kron(np.eye(4),b)
    U=propagation(.2*(na-nb)+V+V.T)
    psi=np.kron(np.ones(4)/2,eye[0]);q=np.indices((2,2,modes)).sum(0).ravel()
    raw=np.outer(psi,psi); twirled=raw*(q[:,None]==q[None,:])
    a,bits=np.indices((2,2)).reshape(2,4);delta=a-bits
    val,vec=eigh(np.sinc((delta[:,None]-delta[None,:])/2))
    marker=np.kron((vec*np.sqrt(np.maximum(0,val)))@vec.T,eye)
    rho0=push(marker,twirled); assert abs(rho0.trace()-1)<1e-10
    def spin(t,th,lag=1,marked=True,sector=None):
        pulse=np.diag(np.exp(-1j*th*na.diagonal()))
        prepared=rho0 if marked else raw
        if sector is not None:
            # Nonselective dephasing isolates one neighbouring-sector coherence
            # in the first harmonic. All charge populations remain unchanged.
            p=(q==sector); prepared=prepared*(p[:,None]==p[None,:])
        s=push(U(t)@pulse,prepared)
        Q=U(lag).conj().T@lowerB@U(lag)
        z=np.trace(Q@s);dz=np.trace(Q@(-1j*(na@s-s@na)))
        return z,dz,lambda a:np.trace(Q@push(np.diag(np.exp(-1j*a*na.diagonal())),s))
    return {'linear':classical,'spin_marker':spin,'spin_01':lambda t,th,lag=1:spin(t,th,lag,sector=2),
            'spin_12':lambda t,th,lag=1:spin(t,th,lag,sector=0),'spin_external_reference':lambda t,th,lag=1:spin(t,th,lag,False)}

def comparison():
    series=[];windows=[]
    for name,fn in build_closed().items():
        grid=np.linspace(0,12,1201)
        for t in grid:
            for th in [0,theta,-theta]:
                z,dz,probe=fn(t,th)
                chi=signed(z,dz)
                eps=1e-5; numerical=np.angle(probe(eps)/probe(-eps))/(2*eps)
                assert abs(chi-numerical)<1e-5
                series.append(dict(model=name,t=t,theta=th,chi=chi,abs_z=abs(z),z_re=z.real,z_im=z.imag,dz_re=dz.real,dz_im=dz.imag,
                                   chi_lag0=signed(*fn(t,th,0)[:2])))
        def chi(t,th): return signed(*fn(t,th)[:2])
        roots=[0.,12.]
        for th in [0.,theta]:
            vals=[chi(t,th) for t in grid]
            for a,b,v,w in zip(grid,grid[1:],vals,vals[1:]):
                if v*w<0: roots.append(brentq(lambda t:chi(t,th),a,b))
        roots=sorted(set(roots))
        for a,b in zip(roots,roots[1:]):
            t=(a+b)/2;v,w=chi(t,0),chi(t,theta)
            if v*w<0: windows.append(dict(model=name,start=a,end=b,bg_sign=int(np.sign(v)),
                                           seed_sign=int(np.sign(w))))
    # Both real and imaginary parts of the interfering response reconstruct exactly.
    indexed={(r['model'],r['t'],r['theta']):r for r in series}
    for t,th in product(grid,[0,theta,-theta]):
        base,lo,hi,lin=[indexed[key,t,th] for key in ('spin_marker','spin_01','spin_12','linear')]
        for col in ['z_re','z_im','dz_re','dz_im']:
            assert abs(lo[col]+hi[col]-base[col])<2e-12
        assert abs(lo['chi']-lin['chi'])<1e-10
    save('closed_series.csv',series);save('closed_windows.csv',windows)
    for t in [1.14,1.25,3.35]:
        for name in sorted(set(r['model'] for r in series)):
            a=[r for r in series if r['model']==name and abs(r['t']-t)<1e-8][:2]
            print(name,t,[(r['chi'],r['abs_z']) for r in a])
    print('windows',[(r['model'],r['start'],r['end']) for r in windows if r['start']<1.3 and r['end']>1])

def li_channel(g_tau,omega_tau,env):
    sA=np.kron(sm,I);sB=np.kron(I,sm);states=np.eye(3)
    coupling=np.kron(sA,np.outer(states[2],states[0]))+np.kron(sB,np.outer(states[2],states[1]))
    Hsys=np.kron(2*occ-I,I)+np.kron(I,2*occ-I)
    free=np.kron(expm(-1j*omega_tau*Hsys),np.eye(3))
    U=(expm(-1j*g_tau*(coupling+coupling.T))@free).reshape(4,3,4,3)
    K=np.einsum('aibj,j->iab',U,env)
    channel=sum(np.kron(k.conj(),k) for k in K)
    assert np.linalg.norm(sum(k.conj().T@k for k in K)-np.eye(4))<1e-12
    return channel

def li_test():
    # Fixed channel during preparation, waiting and readout. Parameters and
    # |++> preparation specified here, independent of the hardware protocol.
    nA=np.kron(occ,I);read=np.kron(I,sm)
    init=np.ones((4,4),complex)/4
    rows=[]
    for phase,env in [('I',[1/np.sqrt(2),-1/np.sqrt(2),0]),('II',[1,0,0]),('III',[1/np.sqrt(2),1/np.sqrt(2),0])]:
        mat=li_channel(.4,.08,env)
        def evolve(power,rho):
            return (np.linalg.matrix_power(mat,power)@rho.ravel(order='F')).reshape(4,4,order='F')
        for th in [0,theta,-theta]:
            rot=np.diag(np.exp(-1j*th*nA.diagonal()))
            s=push(rot,init)
            for n in range(41):
                diff=-1j*(nA@s-s@nA)
                for lag in [1,5,10]:
                    z=np.trace(read@evolve(lag,s));dz=np.trace(read@evolve(lag,diff))
                    rows.append(dict(phase=phase,n=n,lag=lag,theta=th,chi=signed(z,dz),contrast=2*abs(z)))
                s=evolve(1,s)
    save('li_collision.csv',rows)
    for phase in ['I','II','III']:
        counts=[]
        for lag in [1,5,10]:
            table={(r['n'],r['theta']):r for r in rows if r['phase']==phase and r['lag']==lag}
            tests=[(table[n,0],table[n,theta]) for n in range(41)]
            tests=[(a,b) for a,b in tests if min(a['contrast'],b['contrast'])>=.2]
            hits=[(a,b) for a,b in tests if a['chi']*b['chi'] < -1e-10]
            counts.append((lag,len(tests),len(hits)))
        print('Li',phase,counts)

if __name__=='__main__':comparison();li_test()

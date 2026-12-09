"""Covariant two-time collective clock-phase measurement in the archived Hamiltonian."""
import csv
import json
from pathlib import Path
import numpy as np
from clocks import Clocks


def phase_pair_seed(levels):
    """Density of the circular midpoint of two canonical local phase POVMs, at angle zero."""
    a, b = np.indices((levels, levels)).reshape(2, -1)
    difference = a - b
    return np.sinc((difference[:, None] - difference[None, :]) / 2)


def matrix_sqrt(matrix):
    eigenvalues, vectors = np.linalg.eigh(matrix)
    assert eigenvalues.min() > -1e-10
    return (vectors * np.sqrt(np.maximum(0., eigenvalues))) @ vectors.conj().T


def triad_seed(numbers, points):
    """Integrate the two relative angles; the common rotation is integrated analytically."""
    angles = 2*np.pi*(np.arange(points) + .5)/points
    unit = np.exp(1j*angles)
    resultant = 1 + unit[:, None] + unit[None, :]
    orientation = np.arctan2(resultant.imag, resultant.real)
    total = numbers.sum(axis=0)
    out = np.zeros((total.size, total.size), complex)
    for k in range(int(total.max())+1):
        field = np.exp(-1j*k*orientation)
        coeff = np.fft.fft2(field) / points**2
        for i,j in zip(*np.where(total[:,None]-total[None,:] == k)):
            a,b = (numbers[:,i]-numbers[:,j])[:2]
            value = coeff[-a % points, -b % points] * np.exp(1j*np.pi*(a+b)/points)
            out[i,j],out[j,i] = value, value.conjugate()
    assert np.max(np.abs(out.imag))<1e-12
    return out.real


def window(seed, charge, halfwidth):
    k = charge[:,None]-charge[None,:]
    effect = seed * (halfwidth/np.pi)*np.sinc(k*halfwidth/np.pi)
    lam = np.linalg.eigvalsh(effect)
    assert lam.min()>-1e-10 and lam.max()<1+1e-10
    return effect


def unitary(m,t):
    return (m.U*np.exp(-1j*t*m.energy))@m.U.conj().T


def expectation(matrix,rho):
    return np.einsum('ij,ji->', matrix, rho)


def push(U,rho):
    return U @ rho @ U.conj().T


def marker_state(m, charge, pair_seed, mode):
    pure=np.outer(m.psi0,m.psi0.conj())
    if mode=='environment_record':
        return pure
    invariant = pure*(charge[:,None]==charge[None,:])
    # At t=0 the bus is vacuum; the marker reads the common phase of the two occupied clocks.
    instrument=matrix_sqrt(pair_seed)
    posterior=push(instrument,invariant)
    assert abs(posterior.trace()-1)<1e-12
    return posterior


def response(m, rho0, t_kick, terminal, T, checks=False):
    # Both free and conditional ensembles use the same initial phase record and local probe.
    forward=push(unitary(m,t_kick),rho0)
    U=unitary(m,1.)
    rho=push(U,forward)
    derivative=push(U,-1j*(m.nA@forward-forward@m.nA))
    before=unitary(m,T-t_kick-1)
    effect=before.conj().T@terminal@before
    L=m.lowerB
    moment_op=(effect@L+L@effect)/2
    moment=expectation(moment_op,rho)
    probability=expectation(effect,rho).real
    assert probability>1e-9 and abs(moment)>1e-9
    chi=float((expectation(moment_op,derivative)/moment).imag)
    if checks:
        eps=1e-4
        def kicked(angle):
            pulse=np.diag(np.exp(-1j*angle*m.nA.diagonal()))
            return push(U,push(pulse,forward))
        def actual_kraus(data, strength=.1):
            # Direct sequential instrument with a uniform covariant B phase readout.
            identity=np.eye(L.shape[0])
            c=(np.sqrt(1+strength)+np.sqrt(1-strength))/2
            d=(np.sqrt(1+strength)-np.sqrt(1-strength))/2
            probs=[]
            angles=np.arange(16)*2*np.pi/16
            for angle in angles:
                x=np.exp(-1j*angle)*L+np.exp(1j*angle)*L.conj().T
                probs.append(expectation(effect,push(c*identity+d*x,data)).real)
            assert min(probs)>-1e-10
            return np.mean(np.exp(1j*angles)*probs)/strength
        assert abs(actual_kraus(rho)-moment)<2e-12
        diff=np.angle(actual_kraus(kicked(eps))/actual_kraus(kicked(-eps)))/(2*eps)
        assert abs(chi-diff)<1e-6
    return chi,float(probability),float(abs(moment)/probability),moment


def save(name,rows):
    with open(name,'w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)


def run():
    archive=list(csv.DictReader(open('signed_returns.csv')))
    times=[float(r['g_t']) for r in archive if r['angle_deg']=='-30' and r['match'] in ('1','2')]
    m=Clocks(levels=5)
    numbers=np.indices((2,2,m.levels)).reshape(3,-1)
    charge=numbers.sum(axis=0)
    pair=np.kron(phase_pair_seed(2),np.eye(m.levels))
    seeds={'three':triad_seed(numbers,768),'pair':pair}
    rough=triad_seed(numbers,384)
    ident=np.eye(len(charge)); rows=[]; validation={}
    for name in ('internal_marker','environment_record'):
        rho=marker_state(m,charge,pair,name)
        for group,seed in seeds.items():
            for width in (22.5,45.,90.,180.):
                terminal=window(seed,charge,np.deg2rad(width))
                for T in (3.5,4.,5.,6.,8.):
                    for t in times:
                        free,p0,vis0,z0=response(m,rho,t,ident,T)
                        cond,p,vis,z=response(m,rho,t,terminal,T,checks=(width==45 and T==4))
                        if width<180:
                            _,p2,_,z2=response(m,rho,t,ident-terminal,T)
                            assert abs(p+p2-1)<1e-11 and abs(z+z2-z0)<1e-11
                        if width==180: assert abs(cond-free)<1e-12 and abs(p-1)<1e-12
                        rows.append(dict(marker=name,phase_of=group,halfwidth_deg=width,gT=T,gt_kick=t,chi_free=free,chi_future=cond,
                                         magnitude_change_pct=100*(abs(cond/free)-1),pass_probability=p,
                                         first_harmonic_free=vis0,first_harmonic_conditional_weak=vis))
    save('closed_future.csv',rows)
    chosen=[r for r in rows if r['halfwidth_deg']==45 and r['gT']==4 and r['phase_of']=='three']
    assert max(abs(r['chi_free']-float(next(x['chi_B_control'] for x in archive if abs(float(x['g_t'])-r['gt_kick'])<1e-12 and x['angle_deg']=='-30'))) for r in chosen if r['marker']=='environment_record')<2e-7
    validation['main']=chosen
    validation['grid_error_chi']=0.
    phi=.741
    rotate=np.diag(np.exp(1j*charge*phi))
    disconnected=Clocks(levels=5,coupling=0)
    disc=[]
    for r in chosen:
        rho=marker_state(m,charge,pair,r['marker'])
        t=r['gt_kick'];terminal=window(seeds['three'],charge,np.pi/4)
        checks=response(m,push(rotate,rho),t,push(rotate,terminal),4.)
        assert abs(checks[0]-r['chi_future'])<1e-11 and abs(checks[1]-r['pass_probability'])<1e-11
        chi=response(m,rho,t,window(rough,charge,np.pi/4),4.)[0]
        validation['grid_error_chi']=max(validation['grid_error_chi'],abs(chi-r['chi_future']))
        # Average over an independently scrambled final reference.
        erased=terminal*(charge[:,None]==charge[None,:])
        assert np.linalg.norm(erased-ident/4)<1e-12
        bare,_,_,_=response(disconnected,rho,t,ident,4.)
        post,prob,_,_=response(disconnected,rho,t,terminal,4.,checks=True)
        assert abs(bare)<1e-11
        disc.append(dict(marker=r['marker'],gt_kick=t,chi_free=bare,chi_future=post,pass_probability=prob))
    validation['decoupled']=disc
    Path('closed_validation.json').write_text(json.dumps(validation,indent=2))
    print(json.dumps(validation,indent=2))
if __name__=='__main__': run()

"""One fixed oscillating network: frequency selectivity of two different observations."""
import csv
import numpy as np
from spectrum import get, root
from floquet import scale

def phase_row(mod):
    # Scaled tangent dy/dt for normalization of a time advance in seconds.
    from engine import lib,p
    y=mod.hist[0].copy(); m=np.empty((6,6)); force=np.empty(6)
    lib.matrices(p(y),mod.r,p(m),p(force))
    tangent=np.r_[y[6:],np.linalg.solve(m,force)]/scale
    values,vectors=np.linalg.eig(mod.D[:12,:12].T)
    ix=np.argmin(abs(values-1));left=vectors[:,ix].real
    return left/(left@tangent),float(abs(values[ix]-1))

def simulate(mod,beat,sgn,duration_beats=20.5):
    period=mod.P;N=mod.n;num=round(duration_beats*beat)
    f=(5+sgn/beat)/period;omega=2*np.pi*f
    z=np.exp(1j*omega*period/N); b=mod.coeff
    # period drive map starting from zero initial variation, for exp(i*w*t).
    driven=np.zeros(12,complex); states=[];maps=[];flow=np.eye(12)
    for j,c in enumerate(b):
        states.append(driven.copy());maps.append(flow.copy())
        A=c[:12,:12];driven=A@driven+z**j*(c[:12,14]+z*c[:12,15]);flow=A@flow
    left,error=phase_row(mod); e=np.exp(1j*omega*period)
    steady=np.linalg.solve(e*np.eye(12)-flow,driven)
    initial=np.zeros(12,complex);local=0j
    tsub=period*np.arange(N)/N
    response_basis=np.asarray(maps)[:,4,:]*scale[4]
    within=np.asarray(states)[:,4]*scale[4]
    demod=np.exp(-1j*omega*tsub)
    # Impose the phase multiplier exactly equal to unity on the autonomous orbit.
    vals,right=np.linalg.eig(flow)
    r=right[:,np.argmin(abs(vals-1))].real;r/=left@r
    D=flow+(1-vals[np.argmin(abs(vals-1))].real)*np.outer(r,left)
    for k in range(num):
        if k>=num-beat:
            signal=response_basis@initial+e**k*within
            local+=np.mean(signal*demod/e**k)/beat
        initial=D@initial+e**k*driven
    clock=left@initial
    analytic=(left@driven)*(1-e**num)/(1-e)
    assert abs(clock-analytic)<1e-10
    H,T,R=mod([f])[0,:3]
    return dict(radius_mm=round(mod.r*1000),panels=N,sign=sgn,beat_P=beat,duration_P=num,
                f_Hz=f,f0_Hz=1/period,cw_nrad_per_uNm=1e9*abs(H),
                during_nrad_per_uNm=1e9*abs(local),local_direct_T_nrad=1e9*abs(T),local_R_nrad=1e9*abs(R),
                cos_advance_us_per_uNm=1e6*clock.real,sin_advance_us_per_uNm=1e6*clock.imag,
                max_advance_us_per_uNm=1e6*abs(clock),rms_advance_us_per_uNm=1e6*abs(clock)/np.sqrt(2),
                left_neutral_error=error)

if __name__=='__main__':
    rows=[]
    for rad,beat in [(70,52),(85,54)]:
        for n,steps,eps in [(192,19200,.0001),(384,38400,.0004),(768,38400,.001)]:
            mod=get(rad,n,steps,eps)
            for s in (-1,1):
                rows.append(simulate(mod,beat,s))
    with (root/'data'/'selection.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    for r in rows:
        if r['panels']==768:print(r)

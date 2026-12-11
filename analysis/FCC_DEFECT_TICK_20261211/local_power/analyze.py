from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline
from scipy.integrate import trapezoid
from run import cases,filename
from spectrum import path

def admittance(freq, lam, w, gamma):
    return np.sum(w*(1j*freq)/(lam-freq**2+1j*gamma*freq))

def events(t, q):
    cs=CubicSpline(t,q)
    return [brentq(cs,t[i],t[i+1]) for i in np.where((q[:-1]<0)&(q[1:]>=0))[0]]

rows=[]
for c in cases:
    label,n,h,m,k,dt,seed,p,g,kick=c
    d=pd.read_csv(filename(c)+'.gz')
    lam,w=np.loadtxt(path(n,h,m,k),delimiter=',',skiprows=1).T
    t=d.time.to_numpy(); vx=d.vx.to_numpy(); vy=d.vy.to_numpy()
    v=vx+1j*vy
    angle=np.unwrap(np.angle(v))
    def freq(start,end):
        sel=(t>=start)&(t<=end)
        return np.polyfit(t[sel]-start,angle[sel]-angle[sel][0],1)[0]
    a,b=freq(550,680),freq(1200,1390)
    # Theoretical rotation condition is independent of initial data and pump power.
    fun=lambda f:admittance(f,lam,w,g).imag
    # Log-dense full search checks additional candidate branches.
    grid=np.geomspace(.001,10.,2001)
    sign=np.sign([fun(x) for x in grid])
    roots=[brentq(fun,grid[i],grid[i+1]) for i in np.where(sign[1:]!=sign[:-1])[0]]
    root=min(roots,key=lambda x:abs(x-abs(b)))
    ticks=np.array(events(t,d.qy.to_numpy()))
    ticks=ticks[ticks>=700]
    periods=np.diff(ticks)
    ref=2*np.pi/abs(a)
    bad=np.flatnonzero(abs(periods/ref-1)>.01)
    # Start of the first complete good period following the last bad period.
    idx=bad[-1]+1 if len(bad) else 0
    settled=ticks[idx]-700
    sel=(t>=1200)&(t<=1390)
    speed0=np.mean(abs(v[(t>=550)&(t<=680)]))
    om_inst=abs(np.gradient(angle,t,edge_order=2))
    err=np.maximum(abs(om_inst/abs(a)-1),abs(abs(v)/speed0-1))
    last_bad=np.flatnonzero((t>=700)&(err>.01))
    settled_orbit=(t[last_bad[-1]+1]-700) if len(last_bad) else 0.
    reference=pd.read_csv(f'data/no_impulse_m{m:.6f}.csv.gz') if label=='main' else None
    phase_shift=np.nan
    if reference is not None:
        ratio=v[sel]/(reference.vx.to_numpy()[sel]+1j*reference.vy.to_numpy()[sel])
        phase_shift=np.angle(np.mean(ratio/abs(ratio)),deg=True)
    balance=d.energy.iat[-1]-d.energy.iat[0]+trapezoid(d.dissipation,t)-p*t[-1]-d.impulse_work.iat[-1]
    rows.append(dict(label=label,N=n,H=h,mass=m,dt=dt,P=p,gamma=g,impulse=kick,
                     omega_before=abs(a),omega_after=abs(b),signed_omega_before=a,
                     signed_omega_after=b,period=ref,
                     tick_1pct_from_t=settled,tick_1pct_periods=settled/ref,
                     orbit_1pct_time=settled_orbit,orbit_1pct_cycles=settled_orbit/ref,
                     phase_shift_deg=phase_shift,
                     measured_speed=np.mean(abs(v[sel])), predicted_speed=np.sqrt(p*np.real(admittance(root,lam,w,g))),
                     omega_pred=root,other_roots='|'.join(f'{x:.9g}' for x in roots if x!=root),
                     avg_dissipation=np.mean(d.dissipation[sel]),energy_balance_residual=balance,
                     max_speed_variation=np.ptp(abs(v[sel])),bound_port_fraction=m*w[lam>8+1e-8].sum()))
pd.DataFrame(rows).to_csv('data/summary.csv',index=False)

# Passive fixed force from rest and a unit-normalized physical impulse, relative to CM.
# A separate stationary-force spectrum has no deterministic line. For two independent
# white-force components with equal variance P/W, Ito energy input equals P per unit time.
passive=[]; spectra=[];stats=[]
for m in (1.,1+.1576/.12,.25):
    lam,w=np.loadtxt(path(64,32,m,220),delimiter=',',skiprows=1).T
    g=.12; W=w.sum(); a=g/2; nu=np.sqrt(lam.astype(complex)-a*a)
    time=np.arange(0,1400.01,.25)
    def kernels(t):
        t=t[:,None]
        # Both exponentials are non-growing, including overdamped acoustic modes.
        ep=np.exp((-a+1j*nu)*t); em=np.exp((-a-1j*nu)*t)
        impulse_q=(ep-em)/(2j*nu)
        impulse_v=(ep+em)/2-a*impulse_q
        return (impulse_q@w).real,(impulse_v@w).real
    s,v=kernels(time); mask=time>=700
    jump=np.zeros_like(v); jump[mask]=.2*kernels(time[mask]-700)[1]
    force=.10
    passive.extend(zip(np.repeat(m,len(time)),time,force*s,jump,force*s+jump))
    freqs=np.arange(.002,5.001,.002)
    Y=np.array([admittance(x,lam,w,g) for x in freqs])
    ps=.01/W*np.abs(Y)**2
    spectra.extend(zip(np.repeat(m,len(freqs)),freqs,ps))
    late=(time>=1200)
    stats.append([m,np.max(abs(force*s[(time<700)])),np.max(abs((force*s+jump)[late])),
                  np.max(abs(jump[late])),freqs[np.argmax(ps)],max(ps)])
pd.DataFrame(passive,columns=['mass','t','dc_velocity','impulse_delta_velocity','dc_plus_kick_velocity']).to_csv('data/passive.csv.gz',index=False)
pd.DataFrame(spectra,columns=['mass','omega','two_sided_velocity_psd_per_component']).to_csv('data/white_pump_spectrum.csv',index=False)
pd.DataFrame(stats,columns=['mass','dc_peak_abs_velocity_before','late_abs_velocity','late_impulse_change','white_psd_peak_omega','white_psd_peak']).to_csv('data/passive_summary.csv',index=False)

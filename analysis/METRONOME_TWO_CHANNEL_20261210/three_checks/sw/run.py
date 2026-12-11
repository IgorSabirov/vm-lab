"""Horizontal COM, full coupled mechanics, isolated reference and independent-readout cohorts."""
import csv,ctypes as ct,json,subprocess,os
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from scipy.constants import hbar
from scipy.optimize import brentq
here=Path(__file__).resolve().parent;os.chdir(here)
r=json.loads(Path('orbit.json').read_text())
mass=.12+3*(.13+.019+.0086);clock=.13+.019+.0086;arm=.0086*.027-.019*.025
rad=.07;P=r['period_s'];base=np.array(r['state_at_A_turn']); lag=.005;tol=.001
ptr=ct.POINTER(ct.c_double)
def p(a):return a.ctypes.data_as(ptr)
def write(name,rows):
 with open(name,'w',newline='') as f:
    w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)
def x_com(q):
    angles=q[...,2,None]+np.arange(3)*2*np.pi/3
    return q[...,0]+np.sum(clock*rad*np.cos(angles)-arm*np.sin(q[...,3:6])*np.sin(angles),axis=-1)/mass
def v_com(q):
    angles=q[...,2,None]+np.arange(3)*2*np.pi/3
    return q[...,6]+np.sum(-clock*rad*np.sin(angles)*q[...,8,None]-arm*(np.cos(q[...,3:6])*q[...,9:12]*np.sin(angles)+np.sin(q[...,3:6])*np.cos(angles)*q[...,8,None]),axis=-1)/mass
def stats(a,b):
    va,vb=np.var(a,ddof=1),np.var(b,ddof=1)
    se=np.sqrt(np.var((a-a.mean())**2,ddof=1)/len(a)+np.var((b-b.mean())**2,ddof=1)/len(b))
    return [va-vb,va-vb-1.96*se,va-vb+1.96*se]
with TemporaryDirectory() as d:
    temp=Path(d)
    src=Path('dynamics.cpp').read_text();core=src[src.index('using State'):src.index('extern "C" void advance')].replace('double','__float128')
    for f in ('sin','cos','tanh'):core=core.replace('std::'+f+'(',f+'q(')
    (temp/'quad.inc').write_text(core)
    for name,flags in [('dynamics',[]),('com',['-I'+d,'-lquadmath'])]:
        subprocess.run(['g++','-O3','-std=gnu++17','-shared','-fPIC',name+'.cpp',*flags,'-o',str(temp/(name+'.so'))],check=True)
    dyn=ct.CDLL(str(temp/'dynamics.so')); quad=ct.CDLL(str(temp/'com.so'))
    dyn.advance.argtypes=[ptr,ct.c_double,ct.c_int,ct.c_double,ct.c_int,ct.c_int,ptr]
    quad.widths.argtypes=[ptr,ct.c_double,ct.c_double,ct.c_int,ct.c_int,ct.c_int,ptr]
    def advance(q,t):
        a=q.copy();n=max(1,round(t/1e-5));dyn.advance(p(a),rad,0,t/n,n,n,None);return a
    def displacement(q,t,index,amp):
        a=q.copy();b=q.copy();a[index]+=amp;b[index]-=amp
        a,b=advance(a,t),advance(b,t)
        return (x_com(a)-x_com(b))/(2*amp),(v_com(a)-v_com(b))/(2*amp)
    w1=[]
    for ph in np.arange(16)/16:
        q=advance(base,ph*P)
        A,_=displacement(q,lag,0,1e-6);B,C=displacement(q,lag,6,1e-5)
        first=brentq(lambda t:1-displacement(q,t,6,1e-5)[1]-tol,0,.015)
        w1.append(dict(phase=ph,A=A,B_over_tau=B/lag,retained_impulse=C,first_tol_s=first))
    write('w1.csv',w1)
    assert all(max(abs(1-v['retained_impulse']),abs(1-v['A']),abs(1-v['B_over_tau']))<tol for v in w1)
    w2=[]
    for k in range(7):
      for released in (0,1):
        for chirp in (0,1):
          a=np.empty(3);b=np.empty(3)
          for n,arr in [(16,a),(32,b)]:quad.widths(p(base),hbar*10**k,lag,n,chirp,released,p(arr))
          w2.append(dict(k=k,release=released,chirp=chirp,sx0=b[0],sx1=b[1],ratio=b[2],refinement=abs(b[2]-a[2])))
    write('w2.csv',w2)
    assert all(abs(v['ratio']-(1 if v['chirp'] else np.sqrt(2)))<3.6e-8 for v in w2 if v['release'])
# Independent one-shot cohorts at either time, no first read in the late cohort.
# Thermal-like classical preparation widths here refer to a chosen mixed Gaussian, not a bath calibration.
rng=np.random.default_rng(120611);n=100000
sx=1e-6;sv=1e-4;sdet=1e-7
x_early=rng.normal(0,sx,n)+rng.normal(0,sdet,n)
x_late=rng.normal(0,sx,n)+lag*rng.normal(0,sv,n)+rng.normal(0,sdet,n)
# Independent equal second-instrument noise increases raw widths, giving a conservative bound.
raw=np.std(x_early,ddof=1),np.std(x_late,ddof=1)
from scipy.stats import chi2
# Simultaneous >=95% upper bounds on both population widths by Bonferroni.
upper=np.array(raw)*np.sqrt((n-1)/chi2.ppf(.025,n-1))
bound=hbar*lag/(2*np.prod(upper))
controls=[]
# Blind calibration and sham: identical freely propagated cohorts. Positive fault changes the second detector only.
offsets=rng.normal(0,sx,(2,n))+lag*rng.normal(0,sv,(2,n))
noise=rng.normal(0,sdet,(2,n))
for tag,amp in [('sham',1.),('fault_second_rms_x2',2.)]:
    a=offsets[0]+amp*noise[0];b=offsets[1]+noise[1]
    controls.append(dict(case=tag,delta_var_m2_ci=stats(a,b),calibration_noise_delta=stats(amp*noise[0],noise[1]),noise_state_pearson=np.corrcoef(noise[0],offsets[0])[0,1]))
# Uniform impulsive COM measurement, U=exp(-i X P_meter), in the zero-duration limit.
# Its momentum transfer can be calibrated by a later independent velocity read.
zstate=offsets/np.sqrt(sx*sx+(lag*sv)**2)
z2=rng.normal(size=(2,n))
for alpha in (0.,.2):
    kick2=z2*np.exp(alpha*zstate)
    controls.append(dict(case='second_kick_calibration_'+str(alpha),
        rms_velocity_scale=hbar/(2*mass*sdet),
        corr_kick_state=[float(np.corrcoef(kick2[j],zstate[j])[0,1]) for j in (0,1)],
        corr_kick_squared_state=[float(np.corrcoef(kick2[j]**2,zstate[j])[0,1]) for j in (0,1)],
        difference_normalized_kick_variance_ci=stats(kick2[0],kick2[1])))
np.savez_compressed('w3w4_raw.npz',early=x_early,late=x_late,nominal=offsets,second_noise=noise,second_kick_standard=z2)
# In the weak physical meter regime, a phase-dependent gain fault can be seen against a correlation diagnostic.
state=offsets[0]/np.sqrt(sx*sx+(lag*sv)**2)
for amp in (0.,.2):
    detected=noise[0]*np.exp(amp*state)
    controls.append(dict(case='state_dependent_noise_'+str(amp),corr_squared_noise_and_state=np.corrcoef(detected**2,state)[0,1]))
Path('summary.json').write_text(json.dumps(dict(M=mass,tau=lag,tol=tol,nominal_width_m=sx,nominal_velocity_m_s=sv,readout_rms_m=sdet,
    widths_m=raw,independent_lower_M_point=hbar*lag/(2*np.prod(raw)),lower_M_simultaneous95=bound,w4=controls),indent=2))

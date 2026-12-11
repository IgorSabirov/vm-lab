from pathlib import Path
import csv,sys,json,subprocess
import numpy as np
from scipy.optimize import minimize_scalar
here=Path(__file__).resolve().parent
src=here/'source'
def write(name,rows):
    with (here/name).open('w',newline='') as out:
        w=csv.DictWriter(out,rows[0]);w.writeheader();w.writerows(rows)
for unit in ('engine/dynamics','flow','harmonic'):
    if unit=='flow': subprocess.run([sys.executable,'build_tangent.py'],cwd=src,check=True)
    subprocess.run(['g++','-shared','-fPIC','-O3','-std=c++17',unit+'.cpp','-o',unit+'.so'],cwd=src,check=True)
sys.path.insert(0,str(src))
from model import Model,orbit
from exact import exact,particular
seed=json.loads((here.parent/'sw/orbit.json').read_text())
state=np.array(seed['state_at_A_turn']);period=seed['period_s']
def model(r,n):
    q,T=orbit(r/1000,(state,period))
    return Model(r,q,T,n)
m=model(70,3072)
phi=np.arange(1100,1301)/10
# Linear system: build the positive-frequency analytic transfer; each drive rotation rotates all ports.
x=np.linspace(-.060,-.008,151)
y=np.array([m.driven(5/m.T+d)[0][4]*1e9 for d in x])
modes=sorted([(np.angle(z)/(2*np.pi*m.T),-np.log(abs(z))/(2*np.pi*m.T)) for z in m.mu if .016<np.angle(z)/(2*np.pi*m.T)<.04])
A=np.column_stack([np.ones(len(x)),x]+[1/(x+d-1j*w) for d,w in modes])
train=np.arange(len(x))%3!=1
coef=np.linalg.lstsq(A[train],y[train],rcond=None)[0]
f0=8.8555
parts=np.r_[coef[0]+coef[1]*(f0-5/m.T),[c/(f0-5/m.T+d-1j*w) for c,(d,w) in zip(coef[2:],modes)]]
write('fit.csv',[dict(term=label,re=c.real,im=c.imag,abs=abs(c),phase_deg=np.angle(c,deg=True)) for label,c in zip(['background','pole_low','pole_high'],parts)])
write('frequency_phase.csv',[dict(frequency_Hz=5/m.T+d,drive_deg=p,re=(h*np.exp(1j*np.deg2rad(p))).real,im=(h*np.exp(1j*np.deg2rad(p))).imag) for d,h in zip(x,y) for p in phi])
pathrows=list(csv.DictReader((src/'paths.csv').open()))
ps=[r for r in pathrows if r['case']=='dip70' and r['panels']=='768']
controls=[]
for r in ps:
    z1=complex(float(r['translation_re']),float(r['translation_im']));z2=complex(float(r['yaw_re']),float(r['yaw_im']))
    controls.append(dict(channel=r['order'],f=float(r['read_Hz']),amp=abs(z1+z2),translation_phase=np.angle(z1,deg=True),yaw_phase=np.angle(z2,deg=True),depth_db=20*np.log10(abs(z1+z2)/np.hypot(abs(z1),abs(z2)))))
freq_min=minimize_scalar(lambda f:abs(exact(m,f,3072)[0][4]),bounds=(8.851,8.86),method='bounded',options={'xatol':1e-13}).x
direct=[]
for grid in (3072,30720):
    mod=m if grid==3072 else model(70,grid)
    for f in (f0,1.74390):
        h,u,_,_=exact(mod,f,grid)
        for p in (110.,120.,130.):
            ang=np.deg2rad(p);rot=np.exp(1j*ang)
            _,r1=particular(mod,f,(u*rot).real,ang,grid)
            _,r2=particular(mod,f,(u*rot).imag,ang-np.pi/2,grid)
            value=(r1+1j*r2)[4]*1e9
            direct.append(dict(grid=grid,f=f,phi=p,amp=abs(value),angle_error_deg=np.angle(value/(h[4]*1e9*rot),deg=True)))
write('drive_controls.csv',direct)
J=np.loadtxt(src/'root_jacobian.csv',delimiter=',',skiprows=1,usecols=(1,2))
roots=[]
for grid in (3072,30720):
    rf=np.array([73.65303636225191,8.849406489770692])
    def eval_at(k):
        mod=model(k[0],grid); h,*_=exact(mod,k[1],grid)
        return h*1e9
    h=eval_at(rf); floor=abs(h[4])
    rf-=np.linalg.solve(J,[h[4].real,h[4].imag])
    h=eval_at(rf)
    roots.append(dict(grid=grid,R_mm=rf[0],f_Hz=rf[1],B=abs(h[4]),C=abs(h[5]),old_root_fine_grid=floor))
ls=np.genfromtxt(src/'local_scaling.csv',names=True,delimiter=',')
out=dict(paths=controls,fit_rel_heldout=float(np.linalg.norm((A@coef-y)[~train])/np.linalg.norm(y[~train])),fit_at_target_raw=[[p.real,p.imag] for p in parts],
         jacobian_det=float(np.linalg.det(J)),power_slope=np.polyfit(np.log(abs(ls['dR_mm'])),np.log(ls['B_intensity']),1)[0],local_min_freq=freq_min,local_min_amp=abs(exact(m,freq_min,3072)[0][4])*1e9,roots=roots)
(here/'summary.json').write_text(json.dumps(out,indent=2))

# Resolution of the computed zero from a tenfold grid change. Physical damping
# already enters the equations. Add a separate unit-calibrated power floor
# only to the explicitly floored readout column.
floor=max(item['old_root_fine_grid'] for item in roots)
def compose_phase_calibration(z1,z2,theta):
    rot=np.exp(1j*np.deg2rad(theta))
    a,b=z1*rot,z2*rot
    denom=abs(a)**2+abs(b)**2
    return abs(a+b),10*np.log10((abs(a+b)**2+floor**2)/denom)
phase_rows=[]
for r in ps:
    a=complex(float(r['translation_re']),float(r['translation_im']))
    b=complex(float(r['yaw_re']),float(r['yaw_im']))
    for theta in phi:
        amp,db=compose_phase_calibration(a,b,theta)
        phase_rows.append(dict(drive_deg=theta,read_Hz=r['read_Hz'],order=r['order'],
                               amp_nrad_per_uNm=amp,depth_dB_with_floor=db))
write('phase_sweep.csv',phase_rows)
# Recompute the detuning law and width on the same prepared branch.
geo=[]
for dr in [-.8,-.4,-.2,-.1,.1,.2,.4,.8]:
    r0,ft=roots[-1]['R_mm'],roots[-1]['f_Hz']
    mq=model(r0+dr,3072); f=ft-.00122*dr
    for _ in range(3):
        h=exact(mq,f,3072)[0][4]
        dh=(exact(mq,f+1e-6,3072)[0][4]-exact(mq,f-1e-6,3072)[0][4])/2e-6
        f-=np.real(h/dh)
    h=exact(mq,f,3072)[0]*1e9
    resonances=5/mq.T+np.angle(mq.mu)/(2*np.pi*mq.T)
    ix=np.argmin(abs(resonances-f))
    width=-np.log(abs(mq.mu[ix]))/(2*np.pi*mq.T)
    geo.append(dict(radius_mm=r0+dr,dR_mm=dr,dip_Hz=f,B_abs=abs(h[4]),C_abs=abs(h[5]),
                    B_intensity=abs(h[4])**2,B_intensity_with_floor=abs(h[4])**2+floor**2,
                    pole_Hz=resonances[ix],pole_HWHM_Hz=width,pole_Q=resonances[ix]/(2*width)))
write('geometry.csv',geo)
out['resolution_floor_nrad_per_uNm']=floor
out['power_slope']=float(np.polyfit(np.log(np.abs([r['dR_mm'] for r in geo])),
                                   np.log([r['B_intensity'] for r in geo]),1)[0])
(here/'summary.json').write_text(json.dumps(out,indent=2))

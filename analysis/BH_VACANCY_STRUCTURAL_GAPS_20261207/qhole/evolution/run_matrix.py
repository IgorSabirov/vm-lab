"""Run the declared nonlinear experiments, record calibration, diagnostics and raw radial data."""
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

import numpy as np
import scipy
from scipy.integrate import cumulative_trapezoid, solve_bvp
from sphere_audit import CENTER, EPS, FC, GAMMA, H, R, W, exterior, profile

OUT=Path('output')
MODE_AMP=.015
STEPS=(.08,.04,.02)
BOX=40.
ANNULAR_MODELS={}  # Registered by the two-annulus study; metadata are persisted per integration.
TEND=24.

def eigenmode():
    outer=52.
    def region(y,p,s):
        u,du,v,dv=y
        return np.array([du,(H*H+s*s)*u-2*W*s*v,dv,(p+s*s)*v+2*W*s*u])
    def fun(t,y,par):
        return np.vstack((R*region(y[:4],H*H,par[0]),
                          (outer-R)*region(y[4:],H*H-EPS/exterior(R+(outer-R)*t)[0],par[0])))
    def bc(a,b,p):
        return np.array([a[0],a[2],b[0]-R,a[4]-b[0],a[6]-b[2],
                         a[5]-b[1]+GAMMA*b[0],a[7]-b[3],b[4],b[6]])
    t=np.linspace(0,1,210)
    ui=R*np.sinh(t*R)/np.sinh(R); di=R*np.cosh(t*R)/np.sinh(R)
    ue=R*np.exp(-t*(outer-R))
    guess=np.array([ui,di,-.4*ui,-.4*di,ue,-ue,-.4*ue,.4*ue])
    sol=solve_bvp(fun,bc,t,guess,p=[.329],tol=2e-8,max_nodes=10000)
    if not sol.success or abs(sol.p[0]-.32855079)>2e-7: raise ValueError(sol.message)
    def get(x):
        e=np.zeros(len(x),complex)
        for i,r in enumerate(x):
            if r==0:
                y=sol.sol(0);e[i]=y[1]+1j*y[3]
            elif r<=R:
                y=sol.sol(r/R);e[i]=(y[0]+1j*y[2])/r
            elif r<outer:
                y=sol.sol((r-R)/(outer-R));e[i]=(y[4]+1j*y[6])/r
        return e
    return sol.p[0],get

def shell(x,center,width=2.8):
    # Localized annular depression, smooth compact support; no incoming momentum.
    q=(x-center)/width
    out=np.zeros_like(x)
    mask=abs(q)<1.
    out[mask]=(FC-CENTER)*np.exp(1.-1./(1.-q[mask]**2))
    return out

def make_seed(x,kind,sign,s,get,alpha,separation):
    f=np.full(len(x),FC,dtype=complex)
    if kind in ('single','pair'): f=np.array([profile(r)[0] for r in x],complex)
    if kind in ('layer','pair'): f-=shell(x,separation)
    if kind in ANNULAR_MODELS:
        for center,width,depth in ANNULAR_MODELS[kind]:
            f-=depth*shell(x,center,width)
    p=1j*W*f
    if sign:
        df=sign*MODE_AMP*get(x)
        f+=df
        p+=(s+1j*W)*df
    if kind=='pulse':
        # Separate apparatus control, AF massless scalar. Start below trapping.
        f[:]=0.; p=np.exp(-((x-4.)/.9)**2)
        m=alpha*cumulative_trapezoid(x*x*abs(p)**2,x,initial=0)
        p*=np.sqrt(.77/max(m[1:]/x[1:]))
    return np.column_stack((f.real,f.imag,p.real,p.imag))

def write_json(path,obj):
    path.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')

def scan(path):
    return np.atleast_1d(np.genfromtxt(path,delimiter=',',names=True))

def integrate(spec,s,get):
    tag,alpha,kind,sign,dx,box,end,eps,sep=spec
    directory=OUT/tag;directory.mkdir()
    x=np.arange(round(box/dx)+1)*dx
    init=directory/'seed.txt'
    np.savetxt(init,make_seed(x,kind,sign,s,get,alpha,sep),fmt='%.17g')
    seed_sha=hashlib.sha256(init.read_bytes()).hexdigest()
    files=directory/'radial'
    args=['./evolve',str(alpha),str(dx),str(end),str(eps),str(int(kind=='pulse')),str(init),str(files),str(R)]
    start=time.monotonic()
    proc=subprocess.run(args,text=True,capture_output=True)
    elapsed=time.monotonic()-start
    # Identical seeds can be regenerated from the recorded command and checksum.
    init.unlink()
    series=scan(directory/'radial-series.csv')
    events=list(csv.DictReader((directory/'radial-events.csv').open()))
    residuals=[]
    for i in range(3):
        dm=series[f'twogm{i}']-series[f'twogm{i}'][0]
        expected=cumulative_trapezoid(series[f'twogm_dot{i}'],series['t'],initial=0.)
        dq=series[f'Q{i}']-series[f'Q{i}'][0]
        flux=cumulative_trapezoid(series[f'q_flux{i}'],series['t'],initial=0.)
        scale=max(1.,max(abs(series[f'twogm{i}'])),max(abs(expected)))
        residuals.append(dict(mass_max_normalized=float(max(abs(dm-expected))/scale),
                              charge_max_normalized=float(max(abs(dq+flux))/max(1.,max(abs(series[f'Q{i}'])),max(abs(flux))))))
    with (directory/'radial-profiles.csv').open('rb') as src:
        (directory/'profiles.csv.gz').write_bytes(gzip.compress(src.read(),compresslevel=6,mtime=0))
    (directory/'radial-profiles.csv').unlink()
    summary=dict(tag=tag,alpha=alpha,kind=kind,sign=sign,dx=dx,box=box,seed_sha256=seed_sha,
                 requested_t=end,smoothing=eps,separation=sep,annuli=ANNULAR_MODELS.get(kind),command=args,elapsed_seconds=elapsed,
                 exit_code=proc.returncode,stderr=proc.stderr,events=events,
                 last_sample=float(series['t'][-1]),min_out_factor=float(min(series['min_out_factor'])),
                 min_gamma=float(min(series['min_Gamma'])),min_radial_derivative=float(min(series['min_Rprime'])),
                 outer_causal_label=float(series['outer_causal_label'][-1]),balance=residuals)
    write_json(directory/'receipt.json',summary)
    print(tag,proc.returncode,summary['last_sample'],len(events),proc.stderr.strip(),flush=True)
    return summary

def main():
    OUT.mkdir(exist_ok=True)
    subprocess.run(['g++','-O3','-std=c++17','-Wall','-Wextra','evolve.cpp','-o','evolve'],check=True)
    s,get=eigenmode()
    if (OUT/'forecast.json').exists(): raise RuntimeError('Use a fresh output directory')
    cal=integrate(('calibration',.1,'homogeneous',0,.04,BOX,1.,0.,0.),s,get)
    cases=[]
    def add(alpha,kind,sign,dx,box=BOX,end=TEND,eps=0.,sep=0.,suffix=''):
        tag=f'{kind}-a{alpha:g}-s{sign}-dx{dx:g}'+suffix
        cases.append((tag,alpha,kind,sign,dx,box,end,eps,sep))
    for alpha in (0.,.10,.23):
        for sign in (0,1,-1):
            for dx in STEPS:add(alpha,'single',sign,dx,end=12. if alpha==0 else TEND)
    for alpha in (.10,.23):
        add(alpha,'homogeneous',0,.04)
        for kind in ('pair','layer'):
            for dx in STEPS:add(alpha,kind,0,dx,sep=8.)
        for sign in (0,1,-1):
            add(alpha,'single',sign,.04,box=52.,suffix='-wide')
            add(alpha,'single',sign,.04,eps=.015,suffix='-smooth')
        add(alpha,'pair',0,.04,box=52.,sep=8.,suffix='-wide')
        add(alpha,'pair',0,.04,eps=.015,sep=8.,suffix='-smooth')
    # Vary only the annular location, retaining matched isolated-layer controls.
    for a in (.1,.23):
        for distance in (6.5,10.0):
            for kind in ('pair','layer'):
                for dx in (.04,.02):
                    add(a,kind,0,dx,sep=distance,suffix=f'-sep{distance:g}')
    for dx in STEPS:add(1.,'pulse',0,dx,end=10.)
    # Explore the separation of two initially stationary charge depressions.
    for a in (.1,.23):
        for distance in (7.,7.5,8.5,9.,9.5):
            for kind in ('pair','layer'):
                for dx in (.04,.02):
                    add(a,kind,0,dx,sep=distance,suffix=f'-sep{distance:g}')
    # Convergence of first and persistent future marginal surfaces for the
    # candidates identified by the preceding run; no extra incident pulse.
    for a,kind,dist in ((.1,'layer',6.5),(.1,'pair',8.),(.1,'layer',8.),(.23,'layer',6.5)):
        for dx in (.01,.005):
            add(a,kind,0,dx,sep=dist,suffix='' if dist==8 else f'-sep{dist:g}')
        add(a,kind,0,.02,eps=.01,sep=dist,suffix=f'-sep{dist:g}-smooth01')
    for a in (.1,.23):
        add(a,'single',0,.01)
    # Work scales approximately with Nr and number of steps. Expanding domains
    # permit longer steps, while concentrating data can require shorter steps.
    estimate=sum(cal['elapsed_seconds']*(a[5]/BOX)*(.04/a[4])**2*a[6] for a in cases)
    write_json(OUT/'forecast.json',dict(calibration=cal['elapsed_seconds'],cases=cases,
        estimate_seconds=estimate,range_seconds=[estimate*.2,estimate*3],platform=platform.platform(),
        python=sys.version,numpy=np.__version__,scipy=scipy.__version__,source=os.getenv('GITHUB_SHA'),
        compiler=subprocess.check_output(['g++','--version'],text=True).splitlines()[0],mode_s=s,amplitude=MODE_AMP))
    records=[]
    for case in cases:
        records.append(integrate(case,s,get))
        write_json(OUT/'runs.json',records)
    total=sum(row['elapsed_seconds'] for row in records)
    write_json(OUT/'timing.json',dict(actual_seconds=total,estimated_seconds=estimate,actual_over_forecast=total/estimate))
    # A coordinate failure remains a scientific outcome INCONCLUSIVE at that time.
    if any(r['exit_code'] not in (0,3) for r in records):raise RuntimeError('unexpected simulator exit code')

if __name__=='__main__': main()

"""Run CLASS and project onto the exact Planck-lite, ACT and DESI observables."""
import csv
from contextlib import contextmanager
import fcntl
import time
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import PchipInterpolator
from scipy.linalg import cholesky
from planck_lite_py import PlanckLitePy
from pyactlike import ACTPowerSpectrumData

ROOT=Path(__file__).resolve().parent
CASES=['control_control','pulse_A','pulse_B']
NEFF=dict(zip(CASES,[3.045284000869291,3.338751659897108,3.354198393551482]))
CENTER=np.array([.02242,.120,67.4,.965,3.0445-2*.054,.054])
SCALE=np.array([.0002,.002,1.,.006,.012,.01])
CBAO=np.array([[.53**2,-.431*.53*.101],[-.431*.53*.101,.101**2]])
ACTCAL=.005

class Experiment:
    def __init__(self, planck, bbn, lowe):
        self.p=PlanckLitePy(data_directory=str(planck), year=2018,spectra='TTTEEE',use_low_ell_bins=True)
        self.a=ACTPowerSpectrumData(bmin=24)
        self.facs=[cholesky(x,lower=False) for x in (self.p.fisher,self.a.fisher,np.linalg.inv(CBAO))]
        self.low=np.loadtxt(lowe)
        self.grid=np.arange(self.low.shape[0])*1e-4
        self.spl=PchipInterpolator(self.grid,self.low,axis=0)
        self.maxlow=np.max(self.low,axis=0)
        self.bbn={}
        with open(bbn) as f: rows=list(csv.DictReader(f))
        for case in CASES:
            sub=[r for r in rows if r['case']==case]
            self.bbn[case]=PchipInterpolator([float(r['omega_b']) for r in sub],
                                            [float(r['Yp']) for r in sub],extrapolate=False)
        self.powers=np.tile(np.repeat([0,1,2],[self.a.nbintt,self.a.nbinte,self.a.nbinee]),2)
        self.np=len(self.p.X_data)
        self.na=len(self.a.X_data)
        self.bao_slice=slice(self.np+self.na,self.np+self.na+2)
        self.ee_slice=slice(self.np+self.na+2,self.np+self.na+30)

    def project(self,D,bao):
        # CAMB-format columns are ell, D_TT, D_EE, D_BB, D_TE.
        ls,tt,ee,te=D.T
        assert np.array_equal(ls[:4999],np.arange(2,5001))
        fac=2*np.pi/(ls*(ls+1))
        p,a=self.p,self.a
        def bins(arr,lo,hi,off,weight,n):
            return [np.dot(arr[i+off:j+off+1],weight[i:j+1]) for i,j in zip(lo[:n],hi[:n])]
        pv=np.r_[bins(tt*fac,p.blmin_TT,p.blmax_TT,p.plmin_TT-2,p.bin_w_TT,p.nbintt),
                 bins(te*fac,p.blmin,p.blmax,p.plmin-2,p.bin_w,p.nbinte),
                 bins(ee*fac,p.blmin,p.blmax,p.plmin-2,p.bin_w,p.nbinee)]
        av=[]
        for win in (a.win_func_d,a.win_func_w):
            for ix,n,start,arr in ((2,a.nbintt,a.b0,tt),(6,a.nbinte,0,te),(9,a.nbinee,0,ee)):
                k=ix*a.bmax+start
                av.extend(win[k:k+n,1:a.tt_lmax]@(fac*arr)[:a.tt_lmax-1])
        return np.r_[pv,av,bao,ee[:28]]

    def residual(self,vec,pol,lowmode):
        p=self.np; a=p+self.na
        d=[self.p.X_data-vec[:p],self.a.X_data-vec[p:a]*pol**self.powers,
           np.array([38.99,8.632])-vec[self.bao_slice]]
        s=[f@v for f,v in zip(self.facs,d)]
        if lowmode:
            v=vec[self.ee_slice]
            if lowmode=='step':
                j=np.clip((v*1e4).astype(int),0,len(self.grid)-1)
                log=self.low[j,np.arange(28)]
            else:
                # Local shape-preserving interpolation for optimization of the tabulated likelihood.
                j=np.clip(np.searchsorted(self.grid,v,side='right')-1,0,len(self.grid)-2)
                x=v-self.grid[j]
                c=self.spl.c[:,j,np.arange(28)]
                log=((c[0]*x+c[1])*x+c[2])*x+c[3]
            s.append(np.sqrt(np.maximum(2*(self.maxlow-log),0)))
        return np.concatenate(s)

    def values(self,v,pol,lowmode):
        rr=self.residual(v,pol,lowmode)
        chunks=np.split(rr,[self.np,self.np+self.na,self.np+self.na+2])
        return {k:float(d@d) for k,d in zip(('Planck','ACT','DESI','lowE'),chunks)}

def bao(z,h0,wb,wc,n,rd):
    h=h0/100.
    # A flat universe with massless radiation; the photon density follows T0=2.7255 K.
    rad=2.47297533e-5*(1+.227107317660239*n)
    matter=wb+wc
    def dh(redshift):
        u=1+redshift
        return 2997.92458/np.sqrt(h*h+matter*(u**3-1)+rad*(u**4-1))
    return quad(dh,0,z,epsabs=1e-8)[0]/rd,dh(z)/rd

@contextmanager
def class_slot(cache):
    # Multiple independent fits can share a cache and the same memory budget.
    handles=[(cache/('slot%d.lock'%i)).open('a') for i in range(int(os.getenv('QD_CLASS_SLOTS','4')))]
    try:
        while True:
            for handle in handles:
                try:
                    fcntl.flock(handle,fcntl.LOCK_EX|fcntl.LOCK_NB)
                except BlockingIOError:
                    continue
                yield
                return
            time.sleep(.2)
    finally:
        for handle in handles: handle.close()

def solve(case,x,experiment,binary,cache,lmax,precision='archive'):
    p=CENTER+SCALE*np.asarray(x)
    wb,wc,h0,ns,loga_damped,tau=p
    yp=float(experiment.bbn[case](wb))
    if not np.isfinite(yp): raise ValueError(('baryons outside grid',wb))
    he=4.0026032541/4*yp
    params=dict(H0=h0,omega_b=wb,omega_cdm=wc,N_ur=NEFF[case],N_ncdm=0,
                YHe=he/(he+1.00782503223*(1-yp)),T_cmb=2.7255,tau_reio=tau,n_s=ns,
                A_s=np.exp(loga_damped+2*tau)*1e-10,output='tCl,pCl,lCl',lensing='yes',
                l_max_scalars=lmax,format='camb',headers='yes',thermodynamics_verbose=1)
    if precision=='fine':
        params.update(l_logstep=1.06,l_linstep=25,k_per_decade_for_pk=20)
    key=hashlib.sha256(json.dumps(params,sort_keys=True).encode()).hexdigest()
    file=cache/(key+'.npy')
    if file.exists(): return np.load(file)
    with TemporaryDirectory() as work:
        tmp=Path(work)
        params['root']=str(tmp/'fit_')
        ini=tmp/'cosmo.ini'
        ini.write_text(''.join(f'{k} = {v}\n' for k,v in params.items()))
        with class_slot(cache):
            if file.exists(): return np.load(file)
            for attempt in range(3):
                run=subprocess.run([binary,ini],cwd=binary.parent,env={**os.environ,'OMP_NUM_THREADS':'1'},
                                   capture_output=True,text=True)
                if run.returncode not in (-9,137): break
                time.sleep(1+attempt)
            if run.returncode: raise ValueError((run.returncode,run.stdout[-2500:],run.stderr[-1000:],params))
        rd=float(re.search(r'comoving sound horizon rs = ([\d.]+) Mpc',run.stdout)[1])
        dat=np.loadtxt(next(tmp.glob('*cl_lensed.dat')),usecols=(0,1,2,4))
        vec=experiment.project(dat,bao(2.33,h0,wb,wc,NEFF[case],rd))
        with TemporaryDirectory(dir=cache) as scratch:
            path=Path(scratch)/file.name
            np.save(path,vec)
            os.replace(path,file)
        file.with_suffix('.json').write_text(json.dumps(dict(case=case,x=list(x),precision=precision,lmax=lmax))+'\n')
        return vec

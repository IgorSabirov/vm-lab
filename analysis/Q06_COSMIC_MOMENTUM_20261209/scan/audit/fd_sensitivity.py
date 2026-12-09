"""Measure the archived target's sensitivity to CLASS momentum sampling for thermal FD."""
import argparse
from pathlib import Path
import tempfile
import os
import subprocess
import sys
import json

import numpy as np
from scipy.special import expit

SCAN=Path(__file__).resolve().parents[1]
BASE=SCAN.parents[1]/"MATCHED_DM_BBN_20261209"
sys.path.insert(0,str(BASE))
os.environ.setdefault("GITHUB_WORKSPACE",str(BASE.parents[1]))
import spectra as s

def run(executable,out,wide):
    ref=np.loadtxt(BASE/"results/spectra/spectra_z0.csv",skiprows=1,delimiter=",").T
    target=s.crossing(ref[0],ref[4])
    result={}
    with tempfile.TemporaryDirectory() as work:
        d=Path(work)
        x=np.unique(np.r_[0,np.geomspace(1e-7,.1,140),np.linspace(.1,50,2350),np.geomspace(50,280,200)])
        np.savetxt(d/"fd.dat",np.c_[x,2*expit(-x)/(2*np.pi)**3])
        for n in (0,38,76):
            spec=dict(h=s.H,omega_b=s.OB,omega_cdm=1e-10,N_ur=s.NEFF,T_cmb=s.TCMB,YHe=.245,
                      A_s=s.AS,n_s=s.NS,output='mPk',z_pk='0',root=str(d/f'r{n}_'),
                      N_ncdm=1,m_ncdm=910.,T_ncdm=s.TX0/s.T0,omega_ncdm=.12-1e-10,deg_ncdm=1,
                      ncdm_fluid_approximation=3,**{'P_k_max_h/Mpc':6.8,'k_per_decade_for_pk':160})
            if not wide: spec['k_min_tau0']=54500
            if n:
                spec.update(use_ncdm_psd_files=1,ncdm_psd_filenames=str(d/'fd.dat'),
                            ncdm_quadrature_strategy=1,ncdm_N_momentum_bins=n)
            ini=d/'in.ini'
            ini.write_text(''.join(f'{key} = {v}\n' for key,v in spec.items()))
            subprocess.run([executable,str(ini)],cwd=executable.parent,check=True)
            data=np.loadtxt(next(d.glob(f'r{n}_*pk.dat'))).T[:2]
            k=ref[0][(ref[0]>data[0][0])&(ref[0]<data[0][-1])]
            ratio=s.curve(data,k)/s.curve(ref[:2],k)
            result[str(n)]=float(s.crossing(k,ratio))
            print(n,result[str(n)],flush=True)
    out.write_text(json.dumps(dict(k_half=result,archived_target=target,wide=wide),indent=2)+'\n')

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("class_bin",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--wide",action="store_true")
    args=p.parse_args()
    run(args.class_bin.resolve(),args.output,args.wide)

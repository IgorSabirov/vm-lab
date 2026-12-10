"""Compute lensed TT, TE and EE D_ell in microkelvin squared for the three frozen cases."""
import csv
import os
from pathlib import Path
import argparse
import subprocess

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('class_binary',type=Path)
parser.add_argument('bbn_csv',type=Path)
parser.add_argument('output_dir',type=Path)
parser.add_argument('--lmax',type=int,default=8200)
parser.add_argument('--theta100',type=float,help='Hold the acoustic angle fixed and shoot for H0')
args=parser.parse_args()
binary=args.class_binary.resolve()
target=args.output_dir.resolve()
target.mkdir(exist_ok=True,parents=True)
with args.bbn_csv.open() as inp:
    rows=list(csv.DictReader(inp))
for row in rows:
    name=row['case']
    if name not in ('control_control','pulse_A','pulse_B'):
        continue
    yp=float(row['LINX_Yp'])
    he=4.0026032541/4*yp
    params=dict(H0=67.4,omega_b=.02242,omega_cdm=.12,N_ur=row['N_eff'],N_ncdm=0,
                YHe=he/(he+1.00782503223*(1-yp)),T_cmb=2.7255,tau_reio=.054,n_s=.965,
                A_s=2.1e-9,output='tCl,pCl,lCl',lensing='yes',l_max_scalars=args.lmax,
                format='camb',headers='yes',root=str(target/(name+'_')))
    if args.theta100 is not None:
        del params['H0']
        params['100*theta_s']=args.theta100
        params['input_verbose']=1
        params['thermodynamics_verbose']=1
    ini=target/(name+'.ini')
    ini.write_text(''.join(f'{k} = {v}\n' for k,v in params.items()))
    with (target/(name+'.log')).open('w') as log:
        subprocess.run([binary,ini],cwd=binary.parent,env={**os.environ,'OMP_NUM_THREADS':'2'},
                       check=True,stdout=log,stderr=subprocess.STDOUT)
    print(name,flush=True)

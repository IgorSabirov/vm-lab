"""Project BBN outputs on the DR2 Ly-alpha vector with frozen vm-lab CLASS parameters."""
import argparse
import csv
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.interpolate import PchipInterpolator

def class_geometry(binary, neff, yp, H0=67.4):
    he_mass = (4.0026032541 / 4) * yp
    yhe = he_mass / (he_mass + 1.00782503223 * (1-yp))
    with TemporaryDirectory() as name:
        tmp = Path(name)
        opts = dict(H0=H0, omega_b=.02242, omega_cdm=.120, N_ur=neff, N_ncdm=0,
                    YHe=yhe, T_cmb=2.7255, tau_reio=.054, n_s=.965, A_s=2.1e-9,
                    output='tCl', l_max_scalars=30, thermodynamics_verbose=1,
                    headers='yes', root=str(tmp/'geo_'))
        opts['write background'] = 'yes'
        ini = tmp/'case.ini'
        ini.write_text(''.join(f'{k} = {v}\n' for k,v in opts.items()))
        p = subprocess.run([binary,ini],cwd=binary.parent,capture_output=True,text=True,
                           env={**os.environ, 'OMP_NUM_THREADS':'1'},check=True)
        rd = float(re.search(r'comoving sound horizon rs = ([\d.]+) Mpc',p.stdout)[1])
        path = next(tmp.glob('*background.dat'))
        header = next(line for line in path.read_text().splitlines() if 'comov. dist.' in line)
        cols = dict((name.strip(),int(i)-1) for i,name in re.findall(r'(\d+):(.+?)(?=\s+\d+:|$)',header))
        def idx(prefix):
            return next(i for name,i in cols.items() if name.startswith(prefix))
        z, h, dc = np.loadtxt(path,usecols=[idx('z'),idx('H ['),idx('comov. dist.')],unpack=True)
        dm = float(PchipInterpolator(z[::-1],dc[::-1])(2.33))
        dh = 1/float(PchipInterpolator(z[::-1],h[::-1])(2.33))
        return rd, dm, dh

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('class_binary',type=Path)
    parser.add_argument('bbn_results',type=Path)
    parser.add_argument('output_csv',type=Path)
    args=parser.parse_args()
    obs=np.array([38.99,8.632])
    cov=np.array([[.53**2,-.431*.53*.101],[-.431*.53*.101,.101**2]])
    result=[]
    with args.bbn_results.open() as f:
        rows=[r for r in csv.DictReader(f) if r['case'] in ['control_control','pulse_A','pulse_B']]
    for row in rows:
        n=float(row['N_eff'])
        y=float(row['LINX_Yp'])
        rd,dm,dh=class_geometry(args.class_binary.resolve(),n,y)
        vector=np.array([dm,dh])/rd
        u=vector-obs
        result.append(dict(case=row['case'],N_eff=n,Yp_BBN=y,r_drag_Mpc=rd,
                           DM_over_rd=vector[0],DH_over_rd=vector[1],
                           chi2_Lya_fixed=float(u@np.linalg.solve(cov,u)),
                           z_Planck_ACT_DR4=(n-2.74)/.17,
                           z_DESI_DR2_CMB=(n-3.23)/.18,
                           z_Planck2018_BAO=(n-2.99)/.17))
    with args.output_csv.open('w') as f:
        w=csv.DictWriter(f,fieldnames=result[0].keys())
        w.writeheader()
        w.writerows(result)
    dv=np.array([result[2][k]-result[1][k] for k in ('DM_over_rd','DH_over_rd')])
    print('A/B separation in Ly-alpha covariance units',np.sqrt(dv@np.linalg.solve(cov,dv)))
    print(args.output_csv.read_text())

if __name__=='__main__':
    main()

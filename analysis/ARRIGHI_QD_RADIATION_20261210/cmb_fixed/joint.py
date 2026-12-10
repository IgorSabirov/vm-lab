"""Compressed CMB diagnostic and the DR2 Ly-alpha block for the same fixed spectra."""
import argparse
import csv
from pathlib import Path
import re
import numpy as np
from planck_lite_py import PlanckLitePy
from compare import class_geometry

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('spectra_dir',type=Path)
    p.add_argument('act_csv',type=Path)
    p.add_argument('projection',type=Path)
    p.add_argument('planck_data',type=Path)
    p.add_argument('class_binary',type=Path)
    p.add_argument('output_csv',type=Path)
    args=p.parse_args()
    def read(path):
        with path.open() as f: return list(csv.DictReader(f))
    act={r['case']:r for r in read(args.act_csv) if r['bmin']=='24'}
    planck=PlanckLitePy(data_directory=str(args.planck_data.resolve()),year=2018,spectra='TTTEEE',use_low_ell_bins=True)
    ell,tt,te,ee=np.loadtxt(args.planck_data/'Dl_planck2015fit.dat',unpack=True)
    ref=planck.loglike(tt,te,ee,int(ell[0]))
    np.testing.assert_allclose(ref,-293.95586501795134,atol=1e-7,rtol=0)
    rows=[]
    cov=[[.53**2,-.431*.53*.101],[-.431*.53*.101,.101**2]]
    for r in read(args.projection):
        case=r['case']
        source=next(args.spectra_dir.glob(case+'*cl_lensed.dat'))
        ell,tt,te,ee=np.loadtxt(source,unpack=True,usecols=(0,1,4,2))
        c=-2*planck.loglike(tt,te,ee,int(ell[0]))
        log=args.spectra_dir/(case+'.log')
        parsed=re.search(r"found 'h = ([0-9.e+\-]+)'",log.read_text()) if log.exists() else None
        h0=100*float(parsed[1]) if parsed else 67.4
        rd,dm,dh=class_geometry(args.class_binary.resolve(),float(r['N_eff']),float(r['Yp_BBN']),h0)
        u=np.array([dm/rd-38.99,dh/rd-8.632])
        bao=float(u@np.linalg.solve(cov,u))
        v=float(act[case]['chi2_profile'])
        rows.append(dict(case=case,H0=h0,rd_Mpc=rd,chi2_PlanckLite=c,
                         chi2_ACTcut=v,chi2_CMB_compressed=c+v,chi2_Lya=bao))
    for r in rows:
        r['delta_chi2_CMB']=r['chi2_CMB_compressed']-rows[0]['chi2_CMB_compressed']
        r['delta_chi2_CMB_Lya']=r['delta_chi2_CMB']+r['chi2_Lya']-rows[0]['chi2_Lya']
    with args.output_csv.open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    print(args.output_csv.read_text())
if __name__=='__main__':
    main()

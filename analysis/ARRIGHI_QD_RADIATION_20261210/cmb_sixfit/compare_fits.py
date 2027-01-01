"""Combine exact profile scores and compare fitted spectra in the common covariance."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from model import CASES, Experiment, solve, ACTCAL

def main():
    p=argparse.ArgumentParser()
    for k in ('binary','bbn','lowe','planck','cache','summary','out'):
        p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--fits',nargs=3,type=Path,required=True)
    a=p.parse_args()
    ex=Experiment(a.planck,a.bbn,a.lowe)
    fits=[json.loads(f.read_text()) for f in a.fits]
    assert [r['case'] for r in fits]==CASES
    mode=fits[0]['low']
    ref=fits[0]
    data=[]; resids=[]
    for r in fits:
        v=solve(r['case'],r['x'][:6],ex,a.binary.resolve(),a.cache.resolve(),r['lmax'],r['precision'])
        resids.append(ex.residual(v,r['yp2'],None))
        row={k:r[k] for k in ('case','omega_b','omega_c','H0','ln_1e10_As','tau','n_s','yp2','Yp','sum')}
        row['delta_chi2']=r['sum']-ref['sum']
        row['delta_chi2_lowE_step']=row['delta_chi2']
        if mode: row['delta_chi2_lowE_step']+=(r['simall_step']-r['components']['lowE'])-(ref['simall_step']-ref['components']['lowE'])
        for k in ('Planck','ACT','DESI','lowE'):
            row['delta_chi2_'+k]=r['components'][k]-ref['components'][k]
        data.append(row)
    diff=resids[2]-resids[1]
    d2={k:float(u@u) for k,u in zip(['Planck','ACT','DESI'],np.split(diff,[ex.np,ex.np+ex.na]))}
    dd=data[2]['delta_chi2']-data[1]['delta_chi2']
    stat=dict(delta_chi2_B_minus_A=dd,max_L_B_over_A=np.exp(-dd/2),distance2_per_block=d2,
              gaussian_distance_upper_bound=float(np.linalg.norm(diff)),
              definition='Gaussian measurement distance between the two fitted predictions, allowing each hypothesis its fitted cosmology and ACT calibration; lowE is excluded from this distance.')
    with a.summary.open('w') as f:
        w=csv.DictWriter(f,fieldnames=data[0].keys());w.writeheader();w.writerows(data)
    a.out.write_text(json.dumps(stat,indent=2)+'\n')
    print(a.summary.read_text(),stat)
if __name__=='__main__': main()

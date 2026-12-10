"""Fit word B to the noiseless best-fit A prediction in the Gaussian data blocks."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from model import ACTCAL, Experiment, solve

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('A','B','binary','bbn','lowe','planck','cache','out'):
        p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--response',type=Path,help='Use already measured local CLASS spectral derivatives')
    p.add_argument('--workers',type=int,default=2)
    a=p.parse_args()
    e=Experiment(a.planck,a.bbn,a.lowe)
    A,B=(json.loads(q.read_text()) for q in (a.A,a.B))
    def calc(case,x):
        return solve(case,x[:6],e,a.binary.resolve(),a.cache.resolve(),B['lmax'],B['precision'])
    def whiten(v,x):
        return e.residual(v,1+ACTCAL*x[6],None)
    xa,xb=np.array(A['x']),np.array(B['x'])
    target=whiten(calc(A['case'],xa),xa)
    v=calc(B['case'],xb)
    initial=np.linalg.norm(whiten(v,xb)-target)
    best=initial
    best_x=xb.copy()
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        for it in range(2):
            ds=.3*np.eye(6)
            if a.response:
                J=np.load(a.response)['J']
            else:
                plus=list(pool.map(lambda d:calc(B['case'],xb[:6]+d),ds))
                J=np.array([(u-v)/.3 for u in plus]).T
            def res(y):
                return whiten(v+J@(y[:6]-xb[:6]),y)-target
            s=least_squares(res,xb,bounds=(xb-1.5,xb+1.5),gtol=1e-10,xtol=1e-11)
            xb=s.x;v=calc(B['case'],xb)
            dist=np.linalg.norm(whiten(v,xb)-target)
            if dist<best: best,best_x=dist,xb.copy()
    r=dict(generating_case='pulse_A',fit_case='pulse_B',generating_x=xa.tolist(),precision=B['precision'],original_distance=initial,
           after_adjustment_upper_bound=best,delta_chi2_Asimov_upper_bound=best**2,adjusted_x=best_x.tolist(),
           data_blocks=['Planck Plik-lite plus low TT','ACT DR4 cut','DESI Ly-alpha pair'])
    print(r);a.out.write_text(json.dumps(r,indent=2)+'\n')
if __name__=='__main__':main()

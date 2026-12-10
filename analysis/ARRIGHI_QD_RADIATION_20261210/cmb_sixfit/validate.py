"""Check native Planck and ACT costs and LINX interpolation on held-out nodes."""
import csv
import os
from pathlib import Path
import argparse
import json
import numpy as np
from scipy.interpolate import PchipInterpolator
from model import Experiment, CASES

def main():
    p=argparse.ArgumentParser()
    for s in ('planck','bbn','lowe','spectra','bao','output'):
        p.add_argument('--'+s,type=Path,required=True)
    args=p.parse_args()
    e=Experiment(args.planck,args.bbn,args.lowe)
    ob0=.02242
    out={}
    with args.bao.open() as f: rows=list(csv.DictReader(f))
    for case,r in zip(CASES,rows):
        f=next(args.spectra.glob(case+'*cl_lensed.dat'))
        theory=np.loadtxt(f,usecols=(0,1,2,4))
        ell,tt,ee,te=theory.T
        v=e.project(theory,[float(r['DM_over_rd']),float(r['DH_over_rd'])])
        vals=e.values(v,1.003,None)
        pc=-2*e.p.loglike(tt,te,ee,int(ell[0]))
        ac=-2*e.a.loglike(tt,te,ee,1.003)
        assert max(abs(pc-vals['Planck']),abs(ac-vals['ACT']))<1e-7
        spl=e.bbn[case]
        inds=np.arange(1,len(spl.x)-1)
        yp=spl(spl.x)
        err=[]
        for j in inds:
            good=np.arange(len(yp))!=j
            err.append(float(PchipInterpolator(spl.x[good],yp[good])(spl.x[j])-yp[j]))
        out[case]=dict(Planck_err=pc-vals['Planck'],ACT_err=ac-vals['ACT'],Yp_control=float(spl(ob0)),
                       Yp_slope=float(spl.derivative()(ob0)),Yp_loo_max_err=max(abs(np.array(err))),
                       Yp_loo_max_err_inner=max(abs(np.array(err)[2:-2])))
    args.output.write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':main()

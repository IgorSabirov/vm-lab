"""Profile ACT calibration at every saved exact spectrum and retain the best point."""
from pathlib import Path
import argparse
import json
import numpy as np
from scipy.optimize import minimize_scalar
from model import Experiment, CENTER, SCALE, NEFF, ACTCAL

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('cache','planck','bbn','lowe','outdir','fits'):
        p.add_argument('--'+k,type=Path,required=True)
    ar=p.parse_args()
    e=Experiment(ar.planck,ar.bbn,ar.lowe)
    ar.outdir.mkdir(exist_ok=True,parents=True)
    best={}
    counts={}
    for meta in ar.cache.glob('*.json'):
        info=json.loads(meta.read_text())
        case,precision=info['case'],info['precision']
        x=np.array(info['x'][:6])
        v=np.load(meta.with_suffix('.npy'))
        # Only the ACT term depends on its polarization calibration.
        gauss=e.residual(v,1.,None)
        pa=gauss[:e.np]; ds=gauss[e.np+e.na:]
        pc,dc=float(pa@pa),float(ds@ds)
        av=v[e.np:e.np+e.na]
        def act(c):
            resid=e.facs[1]@(e.a.X_data-av*c**e.powers)
            return resid@resid
        fit=minimize_scalar(act,method='bounded',bounds=(.9,1.1),options={'xatol':2e-12})
        for mode,low in [('noee',None),('lowee','smooth')]:
            key=case,precision,mode
            counts[key]=counts.get(key,0)+1
            le=e.values(v,fit.x,low)['lowE'] if low else 0.
            val=pc+dc+fit.fun+le
            if key not in best or val<best[key]['sum']:
                q=CENTER+SCALE*x
                best[key]=dict(case=case,precision=precision,low=low,lmax=info['lmax'],sum=val,
                               omega_b=q[0],omega_c=q[1],H0=q[2],n_s=q[3],ln_1e10_As=q[4]+2*q[5],tau=q[5],
                               Yp=float(e.bbn[case](q[0])),yp2=fit.x,Neff=NEFF[case],
                               simall_step=e.values(v,fit.x,'step')['lowE'],x=[*x,(fit.x-1)/ACTCAL],
                               components=dict(Planck=pc,ACT=fit.fun,DESI=dc,lowE=le),
                               DESI_prediction=v[e.bao_slice].tolist())
    for (case,prec,mode),data in sorted(best.items()):
        mainfile=ar.fits/(f'{case}_{mode}'+('_fine' if prec=='fine' else '')+'.json')
        if mainfile.is_file():
            primary=json.loads(mainfile.read_text())
            if primary['sum']<data['sum']:data=primary.copy()
        data['checked_pool_size']=counts[case,prec,mode]
        (ar.outdir/f'{case}_{mode}_{prec}.json').write_text(json.dumps(data,indent=2)+'\n')
        print(case,prec,mode,round(data['sum'],4),data['checked_pool_size'])
if __name__=='__main__': main()

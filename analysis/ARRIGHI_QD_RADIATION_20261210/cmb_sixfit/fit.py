"""Local forward-model profiling with refreshed spectral derivatives and exact CLASS checks."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import time
import numpy as np
from scipy.optimize import least_squares
from model import Experiment, solve, CENTER, SCALE, NEFF, ACTCAL, ROOT

def fit(args):
    ex=Experiment(args.planck,args.bbn,args.lowe)
    cache=args.cache.resolve()
    cache.mkdir(exist_ok=True,parents=True)
    case=args.case
    def evaluate(x):
        return solve(case,x[:6],ex,args.binary.resolve(),cache,args.lmax,args.precision)
    low=args.low
    if low=='none': low=None
    lo=(np.array([.019,.09,50,.90,2.7,.012])-CENTER)/SCALE
    hi=(np.array([.026,.155,88,1.055,3.15,.16])-CENTER)/SCALE
    lo=np.r_[lo,-25.]; hi=np.r_[hi,25.]
    def evaluate_res(v,x):
        return ex.residual(v,1+ACTCAL*x[6],low)
    if args.start:
        x=np.array(json.loads(args.start.read_text())['x'])
    else:
        p=[.02242,.120,67.4,.965,3.0445-.108,.054] if case=='control_control' else [.02264,.1255,70.0,.975,3.050-.108,.054]
        x=np.r_[(np.array(p)-CENTER)/SCALE,0.]
    if args.offset: x+=np.array([.16,-.13,.21,-.30,.15,-.28,.19])
    nrun=0
    v=evaluate(x)
    best=float(evaluate_res(v,x)@evaluate_res(v,x))
    trace=[]
    jac=None
    output=args.out
    output.parent.mkdir(exist_ok=True,parents=True)
    def record():
        q=CENTER+SCALE*x[:6]
        values=ex.values(v,1+ACTCAL*x[6],low)
        result=dict(case=case, low=low, precision=args.precision,lmax=args.lmax,x=x.tolist(),
                    omega_b=q[0],omega_c=q[1],H0=q[2],n_s=q[3],ln_1e10_As=q[4]+2*q[5],
                    tau=q[5],yp2=1+ACTCAL*x[6],Yp=float(ex.bbn[case](q[0])),Neff=NEFF[case],
                    sum=sum(values.values()),components=values,
                    simall_step=ex.values(v,1+ACTCAL*x[6],'step')['lowE'],
                    DESI_prediction=v[ex.bao_slice].tolist(),trace=trace)
        temp=output.with_suffix('.tmp')
        temp.write_text(json.dumps(result,indent=2)+'\n'); temp.replace(output)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        record()
        for it in range(args.rounds):
            h=args.step*(1.6 if it==0 and not args.start else 1.)
            # A central stencil is used at the final optimum as well as on refinements.
            fresh=(it in (0,2,4,6,8)) or jac is None
            if fresh:
                delta=np.eye(6)*h
                pts=[x[:6]+d for d in delta]
                central=bool(args.start) or it>=2
                if central: pts += [x[:6]-d for d in delta]
                vs=list(pool.map(evaluate,pts)); nrun+=len(pts)
                jac=np.array([(vs[j]-vs[j+6])/(2*h) if central else (vs[j]-v)/h for j in range(6)]).T
                np.savez_compressed(output.with_suffix('.jac.npz'),x=x,v=v,J=jac,h=h,central=central)
            def prediction(y):
                return evaluate_res(v+jac@(y[:6]-x[:6]),y)
            # Limit excursions while the linearized theory is being used.
            radius=3.8 if it<2 else 1.5
            bounds=(np.maximum(lo,x-radius),np.minimum(hi,x+radius))
            pred=least_squares(prediction,x,bounds=bounds,ftol=5e-12,gtol=5e-9,xtol=1e-11,max_nfev=45)
            u=pred.x-x
            model_gain=best-float(pred.fun@pred.fun)
            if np.linalg.norm(u)<.015 and it>=2 and fresh:
                trace.append(dict(round=it,trial_norm=float(np.linalg.norm(u)),model_gain=model_gain,chi2=best))
                record(); break
            # Compare several exact CLASS predictions along the proposed search direction.
            factors=[1.,.5] if it>=2 else [1.]
            pts=[x+f*u for f in factors]
            cand=list(pool.map(evaluate,pts)); nrun+=len(pts)
            scores=[float(evaluate_res(z,y)@evaluate_res(z,y)) for y,z in zip(pts,cand)]
            j=int(np.argmin(scores))
            update=scores[j] < best
            old=best
            if update:
                dx=pts[j][:6]-x[:6]
                if dx@dx>1e-12:
                    jac+=np.outer((cand[j]-v)-jac@dx,dx)/(dx@dx)
                x,v,best=pts[j],cand[j],scores[j]
            log=dict(round=it,exact_gain=old-best,model_gain=model_gain,trial_norm=float(np.linalg.norm(u)),
                     chi2=best,accept=bool(update),jobs=nrun,x=x.tolist())
            trace.append(log);record()
            print(case,low,it,round(best,5),round(model_gain,4),np.round(CENTER+SCALE*x[:6],5),flush=True)
            if not update and it>=2 and fresh and model_gain<.03: break
    return best

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('binary','planck','bbn','lowe','cache','out','start'):
        p.add_argument('--'+n,type=Path,required=n!='start')
    p.add_argument('--case',required=True,choices=list(NEFF))
    p.add_argument('--low',choices=['none','smooth'],default='none')
    p.add_argument('--precision',choices=['archive','fine'],default='archive')
    p.add_argument('--rounds',type=int,default=5)
    p.add_argument('--step',type=float,default=.32)
    p.add_argument('--lmax',type=int,default=8200)
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--offset',action='store_true')
    fit(p.parse_args())

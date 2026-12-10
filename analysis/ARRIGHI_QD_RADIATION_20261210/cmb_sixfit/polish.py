"""Check the reported optimum with direct CLASS evaluations in Fisher eigen-directions."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from scipy.linalg import svd
from model import Experiment, solve, CENTER, SCALE, ACTCAL

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('input','out','planck','lowe','cache','binary','bbn'):
        p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--precision',choices=['archive','fine'],default='archive')
    p.add_argument('--offset-start','--mock-independent-start',dest='offset_start',action='store_true')
    p.add_argument('--local-only',action='store_true',help='Check exact evaluations at the linear-response optimum, without the 7-axis stencil')
    p.add_argument('--radius',type=float,default=.45)
    p.add_argument('--workers',type=int,default=2)
    a=p.parse_args()
    fit=json.loads(a.input.read_text()); case=fit['case']; low=fit['low']
    theory_j=np.load(a.input.with_suffix('.jac.npz'))['J']
    ex=Experiment(a.planck,a.bbn,a.lowe)
    x=np.array(fit['x'])
    def theory(y):return solve(case,y[:6],ex,a.binary.resolve(),a.cache.resolve(),fit['lmax'],a.precision)
    def rr(y,v):return ex.residual(v,1+ACTCAL*y[6],low)
    def score(y,v):r=rr(y,v);return float(r@r)
    v=theory(x)
    raw=score(x,v)
    target=x.copy()
    if a.offset_start: target+=np.array([.65,-.45,.35,-.45,.3,.3,-.3])
    exact=[]
    # First, use the locally measured spectral response, now with exact spectra
    # computed at the requested precision and new parameter proposals.
    for i in range(2):
        def res(y):return rr(y,v+theory_j@(y[:6]-x[:6]))
        trial=least_squares(res,target,gtol=1e-9,xtol=1e-11).x
        tv=theory(trial); f=score(trial,tv); exact.append(f)
        if f<score(x,v): x,v=trial,tv
        target=x
    # Evaluate the exact scalar objective in 7 independent directions
    # including the ACT nuisance; scalar curvature is not assumed equal to Gauss-Newton.
    def local(y):return rr(y,v+theory_j@(y[:6]-x[:6]))
    eps=1e-3*np.eye(7)
    R=np.array([(local(x+d)-local(x-d))/(2e-3) for d in eps]).T
    _,sig,vt=svd(R,full_matrices=False)
    axes=vt/sig[:,None]
    steps=a.radius*axes
    points=[] if a.local_only else [x+d for d in steps]+[x-d for d in steps]
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        vs=list(pool.map(theory,points))
    costs=np.array([score(y,w) for y,w in zip(points,vs)])
    base=score(x,v)
    slope=(costs[:7]-costs[7:])/(2*a.radius)
    curvature=(costs[:7]+costs[7:]-2*base)/a.radius**2
    tests=[]
    if len(slope):
        shift=np.clip(-slope/np.maximum(curvature,1.),-.8,.8)@axes
        tests=[x+shift,x+.5*shift]
    for y in tests:points.append(y);vs.append(theory(y))
    allcost=[score(xx,vv) for xx,vv in zip(points,vs)]
    for xx,vv,f in zip(points,vs,allcost):
        if f<score(x,v):x,v=xx,vv
    q=CENTER+SCALE*x[:6]
    fit.update(x=x.tolist(),precision=a.precision,omega_b=q[0],omega_c=q[1],H0=q[2],
               n_s=q[3],ln_1e10_As=q[4]+2*q[5],tau=q[5],yp2=1+ACTCAL*x[6],
               Yp=float(ex.bbn[case](q[0])),sum=score(x,v),components=ex.values(v,1+ACTCAL*x[6],low),
               DESI_prediction=v[ex.bao_slice].tolist(),simall_step=ex.values(v,1+ACTCAL*x[6],'step')['lowE'],
               polish=dict(initial=raw,exact_proposals=exact,stencil_center=base,radius=a.radius,
                           stencil=costs.tolist(),curvature=curvature.tolist(),slope=slope.tolist()))
    a.out.write_text(json.dumps(fit,indent=2)+'\n')
    print(case,low,a.precision,raw,fit['sum'],flush=True)
if __name__=='__main__':main()

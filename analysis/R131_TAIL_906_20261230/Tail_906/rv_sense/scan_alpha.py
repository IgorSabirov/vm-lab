"""Recompute interpolated shape controls using Nu_906, not a QKE solver."""
import argparse, csv, os, sys, tempfile, subprocess, math
from pathlib import Path
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
sys.dont_write_bytecode=True
import numpy as np
from scipy.optimize import brentq

def save(label,rows):
    rows=list(rows)
    with (out/(label+'.csv')).open('w',newline='')as f:
        w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n')
        w.writeheader(); w.writerows(rows)

@lru_cache(None)
def at(m,alpha,q=3200,scheme='A'):
    a=x[m]
    return core.solve(m,q=q,weak=(1-alpha)*a['electron']+alpha*a['spec'],scheme=scheme)[:3]

def y(m,ref,alpha):
    return core.delta(at(m,alpha),baselines[m,ref])[1]

def one(m):
    vals=np.array([at(m,u)for u in alphas])
    off={k:core.solve(m,heat=0,weak=x['zero'][k])[:3]for k in ('id','selfid')}
    # Transfer the local comoving heating factor only to the distortion.
    s=x[m]['s'][:,None]
    v=core.solve(m,weak=(1-s)*x[m]['electron']+s*x[m]['spec'])[:3]
    assert np.all(np.diff(vals,axis=0)>0)
    return m,vals,off,v

def heal(m,r):
    a=1.e6*np.log(profile[m][:,1]/baselines[m,r][1])
    roots=[]
    for l,h,vl,vh in zip(alphas,alphas[1:],a,a[1:]):
        if vl*vh<0:roots.append(brentq(lambda v:y(m,r,v),l,h,xtol=1e-11))
    assert len(roots)<=1
    v=roots[0]if roots else None
    return dict(name=m,ref=r,Y_0=a[0],Y_1=a[-1],min_Y_step=np.min(np.diff(a)),max_Y_step=np.max(np.diff(a)),max_chord_departure=max(abs(a-a[0]-alphas*(a[-1]-a[0]))),crossings=len(roots),alpha_star=v,loss_from_one=None if v is None else 1-v,residual=None if v is None else y(m,r,v))

def contrast(m,n,u,v,j,q=3200,scheme='A'):
    return core.delta(at(n,v,q,scheme),at(m,u,q,scheme))[j]

def shape(m,n,u,v,j,q=3200,scheme='A'):
    return contrast(m,n,u,v,j,q,scheme)-contrast(m,n,0.,0.,j,q,scheme)

def pair(task):
    m,n=task
    rows=[]; zeros=[]
    f=lambda m,n:1.e6*np.log(profile[n]/profile[m])
    base=f(m,n)
    s=core.delta(scaled[n],scaled[m])-base[0]
    for j,ch in enumerate(core.CH):
        shared=base[:,j]; now=shared[-1]; raw=shared[0]
        attr=now-raw
        lower=contrast(m,n,1.,0.,j); upper=contrast(m,n,0.,1.,j)
        cents=contrast(m,n,1.,.99,j),contrast(m,n,.99,1.,j)
        bounds=.95
        lo=contrast(m,n,1.,bounds,j); hi=contrast(m,n,bounds,1.,j)
        rows.append(dict(src=m,dst=n,channel=ch,C0=raw,C1=now,common_shape=attr,common_min=min(shared),common_max=max(shared),min_common_shape=min(shared-raw),max_common_shape=max(shared-raw),min_independent=lower,max_independent=upper,shape_left_099=cents[1]-raw,shape_right_099=cents[0]-raw,shape_left_095=hi-raw,shape_right_095=lo-raw,common_095=contrast(m,n,bounds,bounds,j)-raw,shape_heat=s[j],shift_heat=s[j]-attr))
        for kind,fun in [('shape',shape),('full',contrast)]:
            sign=attr if kind=='shape'else now
            # Minimal one-sided reduction from (1,1) when each amplitude is in [0,1]
            # under the monotonicity supported by the grid.
            change='right' if sign>0 else 'left'
            def fn(t,q=3200,scheme='A'):
                a,b=(1.,t)if change=='right'else(t,1.)
                return fun(m,n,a,b,j,q,scheme)
            def root(q,scheme):
                if fn(1.,q,scheme)*fn(0.,q,scheme)>0:return None
                return brentq(lambda t:fn(t,q,scheme),0,1,xtol=1e-11)
            t=root(3200,'A')
            if t is not None:
                tlo=root(1600,'A');tR=root(3200,'R')
                zeros.append(dict(src=m,dst=n,channel=ch,quantity=kind,reduce=change,alpha=t,loss_from_one=1-t,loss_q1600=None if tlo is None else 1-tlo,loss_Radau=None if tR is None else 1-tR,residual=fn(t),delta_threshold_q=None if tlo is None else tlo-t,delta_threshold_Radau=None if tR is None else tR-t))
    return rows,zeros

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--source',type=Path,default=Path(__file__).resolve().parent.parent/'Nu_906')
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--jobs',type=int,default=3)
    args=parser.parse_args()
    src=args.source.resolve();out=args.out.resolve();out.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory()as tmp:
        w=Path(tmp)/'work'
        subprocess.run([sys.executable,'-B',src/'prepare.py',w],check=True)
        sys.path.insert(0,str(src));os.chdir(w)
        import core
        from scan import loadcurves
        T,x=loadcurves(src/'results/weak.npz')
        alphas=np.linspace(0,1,65)
        profile={};baselines={};scaled={}
        with ProcessPoolExecutor(args.jobs,mp_context=get_context('fork'))as pool:
            for m,v,off,s in pool.map(one,core.sc):
                profile[m]=v;scaled[m]=s
                for k,b in off.items():baselines[m,k]=b
        print('65-point scans complete',flush=True)
        save('alpha_scan',(dict(name=m,alpha=u,**core.vec(row),Y_id=1.e6*np.log(row[1]/baselines[m,'id'][1]),Y_selfid=1.e6*np.log(row[1]/baselines[m,'selfid'][1])) for m,v in profile.items()for u,row in zip(alphas,v)))
        save('thresholds',(heal(m,r)for m,r in baselines))
        for r in core.read(src/'results/alpha.csv'):
            a,b=r['name'],r['ref'];j=int(float(r['alpha'])*64)
            assert max(abs(core.delta(profile[a][j],baselines[a,b])-np.array([float(r[k])for k in core.CH])))<1.e-6
        with ProcessPoolExecutor(args.jobs,mp_context=get_context('fork'))as pool:res=list(pool.map(pair,core.pairs))
        save('paired', (row for rr,zz in res for row in rr))
        save('paired_roots',(row for rr,zz in res for row in zz))
        print('Matched all 100 archived alpha rows and tested 8 pairs × 3 channels',flush=True)
        os.chdir(src)

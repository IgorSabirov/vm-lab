"""Single right-mask shape coefficient minimizing the unweighted Euclidean length of three log contrasts."""
import argparse, os, subprocess, sys, tempfile, csv
from pathlib import Path
from functools import lru_cache
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
sys.dont_write_bytecode=True
import numpy as np
from scipy.optimize import minimize_scalar
ap=argparse.ArgumentParser()
ap.add_argument('--source',type=Path,default=Path(__file__).resolve().parent.parent/'Nu_906')
ap.add_argument('--out',type=Path,required=True)
a=ap.parse_args()
out=a.out.resolve();src=a.source.resolve()
out.mkdir(exist_ok=True,parents=True)
with tempfile.TemporaryDirectory()as tmp:
    w=Path(tmp)/'work'
    subprocess.run([sys.executable,'-B',src/'prepare.py',w],check=True)
    sys.path.insert(0,str(src));os.chdir(w)
    import core
    from scan import loadcurves
    T,X=loadcurves(src/'results/weak.npz');records=[]
    def fit(m,n,q,scheme):
        def run(k,t):return core.solve(k,q=q,scheme=scheme,weak=t*X[k]['spec']+(1-t)*X[k]['electron'])[:3]
        ref=run(m,1.)
        @lru_cache(None)
        def C(t):return core.delta(run(n,t),ref)
        def loss(t):return np.linalg.norm(C(t))
        fit=minimize_scalar(loss,method='bounded',bounds=(0.,1.),options={'xatol':1e-8})
        assert fit.success
        u=fit.x
        return dict(src=m,dst=n,q=q,scheme=scheme,alpha=u,loss_from_one=1-u,norm_initial=loss(1.),norm_remaining=loss(u),reduction_factor=loss(1.)/loss(u),**core.vec(C(1.),'initial_'),**core.vec(C(u),'remaining_'))
    for m,n in [('MH','VQMH_neff'),('M','VQM_neff')]:
        for q,s in [(3200,'A'),(1600,'A'),(3200,'R')]:
            r=fit(m,n,q,s);records.append(r);print(r,flush=True)
    with (out/'joint.csv').open('w',newline='')as f:
        a=csv.DictWriter(f,records[0].keys(),lineterminator='\n');a.writeheader();a.writerows(records)
    os.chdir(src)

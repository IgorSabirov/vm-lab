"""The conditional ACT likelihood is quartic in calibration.
Test all real stationary points and both endpoints for each cosmology."""
from pathlib import Path
import numpy as np,csv,os,sys
from model import Experiment
from numpy.polynomial.polynomial import polyroots,polyval
d=Path(sys.argv[1])
e=Experiment(Path(os.environ['PLANCK'])/'data',Path(os.environ['BBN']),Path(os.environ['LOWE']))
vs=np.load(d/'observables.npz',allow_pickle=False)
rows=list(csv.DictReader((d/'likelihood.csv').open()))
out=[];bg={}
for r in rows:
    name=r['key'];v=vs[name];p=e.np
    raw=v[p:p+e.na]
    coefficients=np.column_stack([(i==0)*e.a.X_data-raw*(e.powers==i) for i in range(3)])
    G=coefficients.T@e.a.fisher@coefficients
    c=np.array([sum(G[i,j] for i in range(3) for j in range(3) if i+j==k) for k in range(5)])
    cand=[.5,1.5]+[float(t.real) for t in polyroots(np.arange(1,5)*c[1:]) if abs(t.imag)<1e-9 and .5<t.real<1.5]
    best=min(cand,key=lambda x:polyval(x,c))
    mode='smooth' if r['mode']=='lowee' else None
    cost=sum(e.values(v,best,mode).values())
    gain=float(r['sum'])-cost
    assert gain > -1e-8
    key=(r['mode'],r['grid'])
    if r['case']=='control_control':bg[key]=cost
    out.append(dict(key=name,previous=r['yp2'],opt_cal=best,chi2=cost,gain=gain,delta=cost-bg[key],delta_original=r['delta_chi2'],roots_inside=len(cand)-2))
with (d/'conditional.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
print('Max calibration gain',max(r['gain'] for r in out))

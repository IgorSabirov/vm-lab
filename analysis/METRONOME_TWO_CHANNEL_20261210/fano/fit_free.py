"""Test a single free pole and a smooth complex background against withheld frequencies."""
import csv
import numpy as np
from scipy.optimize import least_squares
from spectrum import get,root
rows=[]
for rad in (70,85):
    mod=get(rad,768,38400,.001)
    for lo,hi in ((-.060,-.008),(-.050,-.015)):
        x=np.linspace(lo,hi,151);y=mod(x+5/mod.P)[:,0];norm=max(abs(y));y=y/norm
        train=np.arange(len(x))%3!=1;test=~train
        def prediction(par):
            center,width=par
            A=np.column_stack([np.ones(len(x)),x,1/(x-center-1j*width)])
            c=np.linalg.lstsq(A[train],y[train],rcond=None)[0]
            return A@c
        def residual(par):
            dy=(prediction(par)-y)[train]
            return np.r_[dy.real,dy.imag]
        trials=[least_squares(residual,[f,w],bounds=([-.12,1e-6],[.04,.12]),gtol=1e-13,xtol=1e-13,ftol=1e-13)
                for f in (-.04,-.027,-.018,0) for w in (.005,.02)]
        fit=min(trials,key=lambda trial:trial.cost)
        pred=prediction(fit.x);j=np.argmin(abs(y))
        rows.append(dict(radius_mm=rad,lo=lo,hi=hi,pole_offset_Hz=fit.x[0],pole_halfwidth_Hz=fit.x[1],
                         complex_holdout_RMS=np.linalg.norm((y-pred)[test])/np.linalg.norm(y[test]),
                         at_min_rel=abs(y[j]-pred[j])/abs(y[j])))
with (root/'data'/'free_pole.csv').open('w') as fp:
    w=csv.DictWriter(fp,fieldnames=rows[0]);w.writeheader();w.writerows(rows)

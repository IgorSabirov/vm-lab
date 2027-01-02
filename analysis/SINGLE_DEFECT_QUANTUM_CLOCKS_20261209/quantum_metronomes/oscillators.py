"""Quantum self-sustained oscillators with a common dissipative channel."""
from pathlib import Path
import csv
import json
import numpy as np
from open_model import build
from scipy.sparse.linalg import expm_multiply
from scipy.optimize import brentq

def solve(levels, common, save=False):
    L,rows,cols,v,number,cp,q=build(levels,common)
    dim=levels*levels
    trace=(rows==cols).astype(float)
    rho=np.zeros((dim,dim),complex);rho[rows,cols]=v
    kicked=v*np.exp(-1j*np.pi/3*(number[rows]-number[cols]))
    times=np.linspace(0,12,241)
    trajectory=expm_multiply(L,kicked,start=0,stop=times[-1],num=len(times))
    ca=number[rows]*trace
    cb=(q[rows]-number[rows])*trace
    def corr(z):return (z@cp)/np.sqrt((z@ca).real*(z@cb).real)
    C=corr(v); series=corr(trajectory)
    assert np.max(np.abs(trajectory@trace-1))<2e-11
    last_weight=max(sum(rho.diagonal().real.reshape(levels,levels)[-1,:]),sum(rho.diagonal().real.reshape(levels,levels)[:,-1]))
    recovered=None
    deviation=np.abs(series-C)
    if abs(C)>1e-10:
        threshold=deviation[0]*.1
        above=np.where(deviation>threshold)[0]
        if len(above) and above[-1]+1<len(times):
            ix=above[-1]
            recovered=brentq(lambda t: abs(corr(expm_multiply(t*L,kicked))-C)-threshold,times[ix],times[ix+1])
        assert abs(series[0]/C - np.exp(1j*np.pi/3))<1e-11
    if save:
        with Path(f"oscillator_d{levels}_G{common:g}.csv").open("w") as f:
            w=csv.writer(f);w.writerow(["kappa1_t","Re_C","Im_C","distance_to_steady"])
            w.writerows(zip(times,series.real,series.imag,deviation))
    return dict(levels=levels,common_rate=common,abs_C=float(abs(C)),phase_C=float(np.angle(C)) if abs(C)>1e-10 else None,
                recovered_90pct=recovered,top_population=float(last_weight),occupation_A=float((v@ca).real),stationarity_residual=float(np.linalg.norm(L@v)))
if __name__=="__main__":
    data=[solve(n,G,save=True) for G in [0.,1.,2.,4.] for n in [5,7,9,11]]
    data.append(solve(13,4.,save=True))
    print(json.dumps(data,indent=2))
    Path("oscillators.json").write_text(json.dumps(data,indent=2))

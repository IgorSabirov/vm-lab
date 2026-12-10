"""Thresholds in local B phase. The unchanged synchronized state and B body are the references."""
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import argparse
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from experiment import advance, prepare, D

@lru_cache(None)
def orbit(h):
    y,s,P=prepare(1,h)
    _,_,ev=advance(y,s,1,0,P*2,h)
    y,s,_=advance(y,s,1,0,ev[2][0]+.25*P,h)
    return y,s,P  # origin at B right tick + quarter period, away from switch

@lru_cache(30000)
def on_orbit(phase,h):
    y,s,P=orbit(h)
    z,v,_=advance(y,s,1,0,(2+phase-.25)*P,h)
    return z,v

def state(phase,d,h,hold=False):
    P=orbit(h)[2]
    cur,sgn=on_orbit(phase,h)
    if hold:
        cl=cur.copy();cl[5]=0
        y,s,_=advance(cl,sgn,1,2,d*P,h)
        return y,s
    old,os=on_orbit(phase-d,h)
    y=cur.copy();s=sgn.copy();y[[2,5]]=old[[2,5]];s[0]=os[0]
    return y,s

def tick_error(ev,t):
    ph=np.array([np.interp(t,e,np.arange(len(e))) for e in [ev[0],ev[2]]])
    return ph[0]-ph[1]

def verdict(ev,P,ncy):
    # Count slip relative to the 699 identical B peers. Check both phase return and count.
    t=np.r_[2*P,np.arange(ncy-26,ncy-2,.5)*P]
    err=tick_error(ev,t)
    err-=np.rint(err[0])
    label=round(np.median(err[1:]))
    resid=max(abs(err[1:]-label))
    return label,resid

def outcome(ph,d,h,hold=False,cycles=360):
    P=orbit(h)[2];y,s=state(ph,d,h,hold)
    for ncy in (cycles,max(750,cycles*2),max(1500,cycles*3)):
        _,_,ev=advance(y,s,1,0,ncy*P,h)
        label,resid=verdict(ev,P,ncy)
        if resid<.0008 and label in (-1,0):return label,resid,ncy
    raise RuntimeError((ph,d,h,ncy,label,resid))

def one(job):
    ph,h,hold,tol,cy=job
    low,high=.01,.05
    assert outcome(ph,low,h,hold,cy)[0]==0 and outcome(ph,high,h,hold,cy)[0]==-1
    # Scan neighboring thresholds more efficiently after the common bracket check.
    for d in [.015,.02]:
        if outcome(ph,d,h,hold,cy)[0]==0:low=d
        else:high=d;break
    while high-low>tol:
        d=.5*(low+high)
        if outcome(ph,d,h,hold,cy)[0]==0:low=d
        else:high=d
    a=outcome(ph,low,h,hold,cy);b=outcome(ph,high,h,hold,cy)
    return [ph,h,int(hold),low,high,a[2],b[2],a[1],b[1]]

def turn_phase(h):
    f=lambda x:on_orbit(x,h)[0][5]
    grid=np.linspace(.00001,.49999,35)
    lo,hi=next((u,v) for u,v in zip(grid,grid[1:]) if f(u)>0 and f(v)<0)
    return brentq(f,lo,hi,xtol=5e-15)
def record(name,jobs,workers):
    with ThreadPoolExecutor(workers) as ex:rows=list(ex.map(one,jobs))
    df=pd.DataFrame(rows,columns='phase h hold no_slip slip T_lo T_hi err_lo err_hi'.split())
    df.to_csv(D/(name+'.csv'),index=False)
    print(df[['phase','hold','no_slip','slip']].iloc[np.unique([0,df.no_slip.idxmin(),df.slip.idxmax(),len(df)//2,len(df)-1])].to_string(index=False),flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('name');ap.add_argument('--h',type=float,default=.05)
    ap.add_argument('--n',type=int,default=64);ap.add_argument('--tol',type=float,default=.000003)
    ap.add_argument('--cy',type=int,default=330);ap.add_argument('--phases',nargs='+',type=float);ap.add_argument('--workers',type=int,default=7)
    a=ap.parse_args();orbit(a.h)
    phases=a.phases if a.phases else np.arange(a.n)/a.n
    jobs=[(f,a.h,False,a.tol,a.cy) for f in phases]+[(turn_phase(a.h),a.h,True,a.tol,a.cy)]
    record(a.name,jobs,a.workers)

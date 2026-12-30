from pathlib import Path
import argparse
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from full import ROOT,D,library,vec,ivec,I,F
evolve=library('cluster').evolve
evolve.argtypes=[vec,ivec,I,I,I,F,F,vec,ivec,vec,ivec,I];evolve.restype=I

def advance(y,s,target,cut,T,h):
    steps=int(T/h);last=np.empty(8);ds=np.empty(3,np.int32)
    e=np.empty(int(2*T)+24); ids=np.empty(e.size,np.int32)
    count=evolve(np.ascontiguousarray(y,dtype=float),np.ascontiguousarray(s,dtype=np.int32),target,cut,steps,h,T-steps*h,last,ds,e,ids,len(e))
    if count<0: raise RuntimeError("Insufficient event storage")
    return last,ds,[e[:count][ids[:count]==i] for i in range(3)]

def compress(y,target):
    # Exactly one selected participant and the two homogeneous, freely evolving groups.
    ix=np.array([0 if target==0 else 300,1,301])
    return np.r_[y[0],y[0],y[1+ix],y[1001+ix]],np.asarray(y[2001+ix],dtype=np.int32)

def prepare(target,h):
    row=np.load(D/'captured.npz')['rows'][-1]
    y,s=compress(row,target)
    y,s,ev=advance(y,s,target,0,600,h)
    P=np.median(np.diff(ev[1][-21:]))
    # Put time zero at the next right tick of an undisturbed A.
    _,_,ev=advance(y,s,target,0,2*P,h)
    y,s,_=advance(y,s,target,0,ev[1][0],h)
    return y,s,P

def phase_series(ticks,grid,target):
    ph=np.array([np.interp(grid,tt,np.arange(len(tt))) for tt in ticks])
    weights=np.array([300-(target==0),700-(target==1)])
    # Choosing B as unwrap reference keeps the circular ensemble phase continuous (B is the majority).
    psi=ph[2]+np.angle(weights[1]+weights[0]*np.exp(2j*np.pi*(ph[1]-ph[2])))/(2*np.pi)
    return ph[0]-psi,ph[0]-ph[target+1],ph[0]-ph[2-target]

def difference(pulse,sham):
    d=pulse-sham
    return d-np.rint(d[0])

def metrics(trace,grid,frac):
    def settle(tol):
        bad=np.flatnonzero(np.abs(trace)>tol)
        idx=(bad[-1]+1) if len(bad) else 0
        return grid[idx] if idx<len(grid) and grid[-1]-grid[idx]>=20 else np.nan
    return [settle(frac/2),settle(frac/np.e),settle(frac*.1),settle(frac*.01),
            np.median(trace[-800:]),max(abs(trace[-800:]))]

def trial(job,prepared):
    target,phase,frac,cut,h,cycles=job
    y,s,P=prepared[target];t=(2+phase)*P
    cur,dirs,_=advance(y,s,target,0,t,h)
    old,past,_=advance(y,s,target,0,t-frac*P,h)
    # Same rail speed for both supports at separation. Only focal local state changes.
    cur[1]=cur[0]
    shifted=cur.copy();shift_dir=dirs.copy()
    shifted[[2,5]]=old[[2,5]];shift_dir[0]=past[0]
    _,_,control=advance(cur,dirs,target,cut,cycles*P,h)
    _,_,kicked=advance(shifted,shift_dir,target,cut,cycles*P,h)
    grid=np.arange(2,cycles-2,1/32)
    ref=phase_series(control,grid*P,target)
    kick=phase_series(kicked,grid*P,target)
    traces=[difference(p,b) for p,b in zip(kick,ref)]
    # Phase-vs-time is unwrapped. A whole extra slip cannot count as return.
    raw_drift=(ref[0][-1]-ref[0][0])/(grid[-1]-grid[0])
    freq=[2*np.pi/np.mean(np.diff(tt[-101:])) for tt in control]
    vals=[]
    for tr in traces:vals.extend(metrics(tr,grid,frac))
    modulo=traces[0]-np.rint(traces[0])
    vals+=metrics(modulo,grid,frac)
    turns=np.rint(traces[0]).astype(int)
    vals+=[turns[-1],grid[np.flatnonzero(np.diff(turns))[-1]+1] if np.any(np.diff(turns)) else np.nan]
    max_sham=np.ptp(ref[0]); base_lag=(ref[0][0]+.5)%1-.5
    obs=[n for n in [2,5,10,20,50,100,200,400,800] if n<cycles-2]
    points=[[target,phase,frac,cut,h,n,traces[0][int((n-2)*32)]] for n in obs]
    return [target,phase,frac,cut,h,cycles,P,base_lag,max_sham,raw_drift,*freq,*vals],points,grid,traces[0]

metric_names=[m+'_'+ref for ref in ['ensemble','peer','other','modulo'] for m in ['half','e_fold','r90','r99','late','late_max']]
cols='target phase fraction cut h cycles period sham_lag sham_range drift_per_period w_focal w_A w_B'.split()+metric_names+['slips','last_slip']
def main():
    p=argparse.ArgumentParser()
    p.add_argument('name');p.add_argument('--phases',type=int,default=24)
    p.add_argument('--cycles',type=int,default=500);p.add_argument('--h',type=float,default=.05)
    p.add_argument('--delays',nargs='+',type=float,default=[.05])
    a=p.parse_args();pr=[prepare(target,a.h) for target in [0,1]]
    jobs=[(g,(i+.5)/a.phases,d,c,a.h,a.cycles) for g in [0,1] for i in range(a.phases) for d in a.delays for c in [0,1]]
    df=[];rows=[];decades=[]
    with ThreadPoolExecutor(6) as pool:
        for res,points,grid,tr in pool.map(lambda job:trial(job,pr),jobs):
            df.append(res);rows+=points
            if res[1]==jobs[0][1]:decades.append(tr)
    out=pd.DataFrame(df,columns=cols);out.to_csv(D/(a.name+'.csv'),index=False)
    pd.DataFrame(rows,columns='target phase fraction cut h cycle err'.split()).to_csv(D/(a.name+'_points.csv'),index=False)
    np.savez_compressed(D/(a.name+'_examples.npz'),grid=grid,traces=np.stack(decades))
    print(out.groupby(['target','fraction','cut']).agg({'r90_ensemble':['min','median','max','count'],'r99_ensemble':'median','late_ensemble':['min','max'],'drift_per_period':'median'}).to_string())
if __name__=='__main__':main()

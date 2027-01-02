"""Capture from independent phases, mechanically delay one pendulum and intervene."""
import csv
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from engine import run, latch, initial, assess, wrap, crossings, tickphase

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'output'
OUT.mkdir(exist_ok=True)
rng=np.random.default_rng(490317)
starts=list(rng.uniform(-np.pi,np.pi,(12,3)))
starts += [np.array([.012,-.015,.006]), np.array([0,2.107,-2.13]),
           np.array([0,-2.107,2.13])]
MASK={'free':0,'translation_only':4,'rotation_only':3,'fixed':7}
def write(name,rows):
    with (OUT/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def mapped(fn,tasks):
    with ThreadPoolExecutor(max_workers=4) as pool: return list(pool.map(fn,tasks))
def capture(job):
    r,i,dt,horizon=job
    t,Y,y=run(initial(starts[i]),r,horizon,dt)
    mode,err,*gaps=assess(t,Y)
    tail=Y[t>t[-1]-15]
    return dict(radius_mm=round(1000*r),start=i,kind='random' if i<12 else 'near_symmetric',
                phase0=starts[i][0],phase1=starts[i][1],phase2=starts[i][2],dt=dt,
                horizon=horizon,mode=mode,error_deg=err,gap01_deg=gaps[0],gap12_deg=gaps[1],
                gap20_deg=gaps[2],xy_rms_mm=1000*np.sqrt(np.var(tail[:,0])+np.var(tail[:,1])),
                yaw_rms_mrad=1000*np.std(tail[:,2]))
def prepare(r,dt,forced=False):
    ic=initial([.4,.4,.4] if forced else starts[0])
    y=run(ic,r,90 if forced else 1050,dt,stride=100)[2]
    t,Y,_=run(y,r,7,dt,stride=1)
    peaks=crossings(t,Y[:,9],up=False)
    peak=peaks[-2]
    period=np.median(np.diff(peaks[-6:-1]))
    # Re-integrate the last fraction of a step until the right turning event.
    from scipy.optimize import brentq
    i=np.searchsorted(t,peak)-1
    def speed(h): return run(Y[i],r,h,dt,stride=1)[2][9]
    h=brentq(speed,0,t[i+1]-t[i],xtol=1e-14)
    end=run(Y[i],r,h,dt,stride=1)[2]
    t0=t[i]+h
    pre=t[:i:5]-t0; vals=Y[:i:5]
    return end,period,pre,vals
def analyse(t,Y,P,h,base_gaps):
    steps=np.arange(-4.,t[-1]/P-1.2,.2)
    ph=tickphase(t,Y,steps*P)
    raw=np.roll(ph,-1,axis=1)-ph
    changes=raw-base_gaps
    err=np.max(np.abs(wrap(changes)),axis=1)*360
    ok=(steps>=h/P)&np.all(np.isfinite(changes),axis=1)
    tail=(steps>steps[-1]-20)
    corrected=np.nanmedian(changes[tail],axis=0)
    bad=np.flatnonzero(ok & (err>=3.))
    good=np.flatnonzero(ok & (err<3.))
    last=bad[-1] if len(bad) else (np.flatnonzero(ok)[0]-1)
    after=good[good>last]
    rec=steps[after[0]]-h/P if len(after) and steps[-1]-steps[after[0]]>=20 else np.nan
    slips=np.rint(corrected).astype(int)
    branch,brancherr,*_=assess(t,Y)
    sample=np.arange(0,min(361,int(steps[-1])))
    clock=lambda idx: np.interp(sample,steps[ok],changes[ok,idx])
    # Changes for tag relative to unperturbed nodes, unwrapped and in cycles.
    trace=np.stack((sample,-clock(0),clock(2),np.interp(sample,steps[ok],err[ok])),axis=1)
    return dict(final_mode=branch,end_error_deg=float(np.max(err[tail])),return_cycles=rec,
                tag_minus_1_turns=float(-corrected[0]),tag_minus_2_turns=float(corrected[2]),
                slip_vs_1=int(-slips[0]) if np.isfinite(rec) else '',
                slip_vs_2=int(slips[2]) if np.isfinite(rec) else ''),trace
def trial(job):
    r,dt,forced,prep,delay,control,window=job
    state,P,pre,vals=prep
    t0=np.r_[pre,0.]; v0=np.vstack([vals,state])
    ph=tickphase(t0,v0,np.arange(-4,-1,.1)*P)
    base=np.median(np.roll(ph,-1,axis=1)-ph,axis=0)
    # Stop the tagged pendulum at its own right turning point, without changing
    # board velocity. Its coordinate remains locked while the board is dynamical.
    hold=delay*P
    start=latch(state,r,8)
    th,yh,release=run(start,r,hold,dt,mask=8,stride=5)
    mask=MASK[control]; restart=latch(release,r,mask) if mask else release
    duration=1050
    end_of_control=duration if window<0 else window*P
    tc,yc,ys=run(restart,r,end_of_control,dt,mask=mask,stride=5)
    tf,yf,_=run(ys,r,duration-end_of_control,dt,stride=5)
    # All trajectories share the same tick-count origin, prior to any operation.
    t=np.r_[pre,th[:-1],hold+tc,hold+end_of_control+tf[1:]]
    Y=np.vstack([vals,yh[:-1],yc,yf[1:]])
    report,trace=analyse(t,Y,P,hold,base)
    row=dict(radius_mm=round(1000*r),prepared_zero=int(forced),dt=dt,delay_P=delay,
             period_s=P,control=control,window_P=window,**report)
    return row,trace
def main():
    tasks=[(r,i,.002,1050) for r in (.070,.085,.480) for i in range(len(starts))]
    tasks += [(r,0,.001,1050) for r in (.070,.085,.480)]
    rows=mapped(capture,tasks)
    write('capture',rows)
    jobs=[]
    for r,force in [(.070,False),(.085,False),(.480,False),(.085,True)]:
        for dt in (.002,.001):
            prep=prepare(r,dt,force)
            for delay in ([0.,.1,.4,.6] if dt==.002 else [.1]):
                for name in MASK:
                    jobs.append((r,dt,force,prep,delay,name,-1))
                if dt==.002 and delay in (0.,.1,.4):
                    for name in ('translation_only','rotation_only','fixed'):
                        jobs.append((r,dt,force,prep,delay,name,10))
    res=mapped(trial,jobs); write('delay',[r for r,tr in res])
    ts=[]
    for row,trace in res:
        for cyc,rel1,rel2,err in trace:
            ts.append(dict(**{k:row[k] for k in ['radius_mm','prepared_zero','dt','delay_P','control','window_P']},
                           cycle_from_hold_start=int(cyc),tag_minus_1_change_turns=rel1,
                           tag_minus_2_change_turns=rel2,wrapped_error_deg=err))
    write('transients',ts)
if __name__=='__main__': main()

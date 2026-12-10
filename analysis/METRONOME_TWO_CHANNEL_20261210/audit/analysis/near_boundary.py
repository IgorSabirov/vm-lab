"""Refine the original latch intervention starting on a converged periodic orbit."""
import csv
from concurrent.futures import ThreadPoolExecutor
from floquet import out, np, prepare, shoot, scale
from engine import run,latch,assess
from experiment import MASK

def endpoint(task):
    r,y,P,dt,delay,kind,window=task
    start=run(latch(y,r,8),r,delay*P,dt,8,stride=20000)[2]
    m=MASK[kind]
    if m: start=latch(start,r,m)
    if window: start=run(start,r,window*P,dt,m,stride=20000)[2]
    # Extend ambiguous results until the same terminal criterion as in the source is met.
    elapsed=0
    for extra in (240,240,500):
        start=run(start,r,extra,dt,stride=20000)[2]
        t,Y,start=run(start,r,17,dt,stride=max(1,round(.002/dt)))
        elapsed+=extra+17
        mode,err,*_=assess(t,Y)
        if mode in ('minus','plus'): break
    return dict(radius_mm=round(1000*r),dt=dt,delay_P=delay,control=kind,window_P=window,
                final_mode=mode,error_deg=err,observation_s=elapsed)

def main():
    tasks=[]
    for r,imp,yaw in ((.07,.33208984375,.33272),(.085,.331796875,.33248)):
        state,P,*_=prepare(r,.001)
        u,row=shoot(np.r_[state/scale,P],r,19200)
        for dt in (.00025,.000125,.0000625):
            for delay,opts in ((.3316,[('free',10),('translation_only',10),('rotation_only',10),('fixed',10),('rotation_only',0),('fixed',0),('translation_only',0)]),
                               (imp,[('free',10),('rotation_only',0)]),
                               (yaw,[('free',10),('translation_only',10)])):
                tasks.extend((r,u[:-1]*scale,u[-1],dt,delay,k,w) for k,w in opts)
    with ThreadPoolExecutor(4) as pool, (out/'near_boundary.csv').open('w') as f:
        writer=None
        for row in pool.map(endpoint,tasks):
            if writer is None: writer=csv.DictWriter(f,fieldnames=row);writer.writeheader()
            writer.writerow(row);f.flush()
if __name__=='__main__':main()

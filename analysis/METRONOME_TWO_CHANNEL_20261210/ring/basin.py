"""Which mechanically available motion during the first 10 periods changes the basin?"""
import csv
import numpy as np
from experiment import prepare,run,latch,assess,MASK,write,mapped,OUT
def branch(job):
    r,dt,prep,delay,kind=job
    state,P,*_=prep
    y=run(latch(state,r,8),r,delay*P,dt,8,stride=300)[2]
    m=MASK[kind]
    y=latch(y,r,m) if m else y
    y=run(y,r,10*P,dt,m,stride=300)[2]
    y=run(y,r,750,dt,stride=500)[2]
    t,Y,y=run(y,r,17,dt,stride=5)
    mode,err,*gaps=assess(t,Y)
    return dict(radius_mm=round(r*1000),dt=dt,delay_P=delay,first_ten=kind,final_mode=mode,error_deg=err)
def main():
    jobs=[]
    for r in (.07,.085):
        prep=prepare(r,.002)
        for delay in np.round(np.arange(.13,.401,.01),3):
            for kind in MASK: jobs.append((r,.002,prep,delay,kind))
    rows=mapped(branch,jobs)
    write('basin',rows)
    cases=[]
    for r in (.07,.085):
        split=[]
        for delay in sorted(set(x['delay_P'] for x in rows)):
            vals=[x['final_mode'] for x in rows if x['radius_mm']==round(r*1000) and x['delay_P']==delay]
            if len(set(vals))>1 and 'unsettled' not in vals:split.append(delay)
        print(r,'different outcomes at delays',split,flush=True)
        if split:
            for dt in (.001,.0005):
                prep=prepare(r,dt)
                for d in sorted(set([split[0],split[len(split)//2],split[-1]])):
                    for kind in MASK: cases.append((r,dt,prep,d,kind))
    if cases:write('basin_refined',mapped(branch,cases))
if __name__=='__main__':main()

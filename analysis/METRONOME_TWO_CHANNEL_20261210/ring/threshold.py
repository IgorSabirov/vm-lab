"""Local boundary of chirality change. Short clamps and instantaneous-latch shams."""
import numpy as np
from experiment import prepare,run,latch,assess,MASK,write,mapped

def classify(r,dt,prep,d,name,window):
    s,P,*_=prep
    y=run(latch(s,r,8),r,d*P,dt,8,stride=500)[2]
    m=MASK[name]
    y=latch(y,r,m) if m else y
    if window: y=run(y,r,window*P,dt,m,stride=500)[2]
    y=run(y,r,980,dt,stride=500)[2]
    t,Y,_=run(y,r,17,dt,stride=5)
    mode,err,*_=assess(t,Y)
    if mode not in ('plus','minus'):
        raise RuntimeError(f'Undecided at {r,dt,d,name,window}: {err} degrees')
    return mode
def bounds(job):
    r,dt,prep,kind,window=job; lo=.33;hi=.34
    assert classify(r,dt,prep,lo,kind,window)=='plus' and classify(r,dt,prep,hi,kind,window)=='minus'
    for _ in range(9):
        mid=(lo+hi)/2
        if classify(r,dt,prep,mid,kind,window)=='plus':lo=mid
        else:hi=mid
    return dict(radius_mm=round(r*1e3),dt=dt,control=kind,window_P=window,plus_delay=lo,minus_delay=hi)
def main():
    prep={(r,dt):prepare(r,dt) for r in (.07,.085) for dt in (.002,.001,.0005)}
    jobs=[]
    for r in (.07,.085):
        for k in MASK:
            for window in ([10] if k=='free' else [10,0]):
                jobs.append((r,.001,prep[r,.001],k,window))
    rows=mapped(bounds,jobs);write('thresholds',rows)
    example=[]
    for r in (.07,.085):
        vals=[x for x in rows if x['radius_mm']==round(r*1e3) and x['window_P']==10 and x['control'] in ('translation_only','rotation_only')]
        vals.sort(key=lambda x:x['plus_delay'])
        test=(vals[0]['minus_delay']+vals[1]['plus_delay'])/2
        print(r, 'sample',test,flush=True)
        for dt in (.002,.001,.0005):
            for k in MASK:
                for window in ([10] if k=='free' else [10,0]):
                    example.append((r,dt,prep[r,dt],test,k,window))
    def sample(z):
        r,dt,pr,d,k,w=z
        return dict(radius_mm=round(r*1e3),dt=dt,delay_P=d,control=k,window_P=w,mode=classify(*z))
    write('same_delay',mapped(sample,example))
if __name__=='__main__':main()

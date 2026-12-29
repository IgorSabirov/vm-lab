"""Replay all supplied block candidates, checking a symbolic continuation, or a tagged period."""
import sys,csv,json
from pathlib import Path
inputs=Path(__file__).parent/'input'
sys.path.insert(0,str(inputs))
from affine import start,tick,prove
from covers import parse,step
def check(w,s,anchor,r,period):
    if period:
        init=z=parse(w)
        for i in range(int(period)):z=step(z,s)[1]
        assert any(init==z[i:]+z[:i] for i in range(len(z)))
        return dict(word=w,sign=s,bounded_period=int(period),kappa='0')
    t=0;p,x=start(w,s)
    while t<int(anchor):
        dt,x,_=tick(x,p,s);t+=dt
    assert t==int(anchor)
    x0=x;t0=t
    for i in range(int(r)):
        dt,x,_=tick(x,p,s);t+=dt
    a=prove(x0,x,int(r),p,s)
    assert a['duration0']==t-t0
    return dict(word=w,sign=s,anchor=t0,state=x0,p=p,**{k:v for k,v in a.items() if k not in ('durations','contacts')})
if __name__=='__main__':
    d=Path(sys.argv[1])
    need=sorted({(a['word'],int(a['sign'])) for a in csv.DictReader((d/'stop.csv').open()) if a['cohort']=='extra'})
    tasks=list(csv.reader((inputs/'extra_schedule.csv').open()))[1:]
    assert [(w,int(s))for w,s,*args in tasks]==need and len(need)==156
    with (d/'extra.jsonl').open('w') as out:
        for w,s,*args in tasks:print(json.dumps(check(w,int(s),*args)),file=out,flush=True)

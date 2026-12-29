"""Select geometry targets on extra starts. No fit from contact data."""
import sys,json,csv
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent/'input'))
from affine import start,tick,prove
from collections import defaultdict
def geom_proof(z,s,limit=5000):
    p,x=start(z,s);seen=defaultdict(list);series=[];t=0
    for index in range(limit):
        n,ys,c=x
        key=(c,tuple(sorted(range(len(ys)),key=ys.__getitem__)),tuple((i,j,(u-v)%n)for i,u in enumerate(ys[:p]) for j,v in enumerate(ys[p:])if (u-v)%n<2))
        for prev in reversed(seen[key][-5:]):
            t0,x0=series[prev]
            if x==x0:return dict(word=z,sign=s,bounded_period=t-t0,kappa="0")
            if n<=x0[0]:continue
            if prev*2<index and index>100:continue
            try:result=prove(x0,x,index-prev,p,s)
            except AssertionError:continue
            assert result['duration0']==t-t0
            return dict(word=z,sign=s,anchor=t0,state=x0,p=p,**{k:v for k,v in result.items()if k not in ('contacts','durations')})
        seen[key].append(index);series.append((t,x));dt,x,_=tick(x,p,s);t+=dt
    return dict(word=z,sign=s,checked_blocks=limit)
out=Path(sys.argv[1])
words=sorted({(r['word'],int(r['sign']))for r in csv.DictReader((out/'stop.csv').open())if r['cohort']=='extra'})
with (out/'extra.jsonl').open('w') as f:
    for z,s in words:
        r=geom_proof(z,s)
        print(json.dumps(r),file=f,flush=True)

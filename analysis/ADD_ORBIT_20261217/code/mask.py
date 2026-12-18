"""Data reduction. No event type used in the feature values. Orientations concealed per trajectory."""
import itertools,csv,random,sys,hashlib
from pathlib import Path
from collections import defaultdict
root=Path(sys.argv[1]);base=Path(__file__).resolve().parents[1];rng=random.Random(817230)
features=[];link=[];checks=0;largest=0;events_count=0;spans=0
full=['past_w','past_all','future_w','future_all','rise','fall','total_w','total_segments','pairs_observed','max_w','crossings_origin']
def reduce_stream(lines,T):
    global checks,events_count,spans,largest
    bypair=defaultdict(list);start={}; early=[0,0];late=[0,0]
    for a in lines:
        _,direction,t,i,j,deck,k,pos=a
        direction=int(direction);t=int(t);key=(int(i),int(j));val=int(deck)
        events_count+=1
        if not t:
            if direction==1:
                start[key]=(val,int(k))
            else:
                v,h=start.pop(key)
                assert h==-int(k) and val==v
                checks+=1
                continue
        bypair[key].append((direction*t,val))
    assert not start
    rise=fall=wcount=allcount=mx=0;cross=0
    for series in bypair.values():
        series.sort();prev=None
        for (t,a),(u,b) in zip(series,series[1:]):
            assert t<u
            w=abs(a-b);z=int(w!=0)
            if w>mx:mx=w
            wcount+=z;allcount+=1
            if prev is not None:
                rise+=int(z>prev);fall+=int(z<prev)
            prev=z
            if t>=0 and 2*u>T:late[0]+=z;late[1]+=1
            elif u<=0 and -2*t>T:early[0]+=z;early[1]+=1
            elif t<0<u:cross+=1
    largest=max(largest,mx);spans+=allcount
    return [*early,*late,rise,fall,wcount,allcount,len(bypair),mx,cross]
for fn in sorted((base/'design').glob('*.txt')):
    block=fn.stem
    with (root/'run'/block/'events.csv').open() as f:
        it=csv.reader(f);next(it)
        groups=itertools.groupby(it,key=lambda a:a[0])
        evt,lines=next(groups,(None,None))
        for line in fn.read_text().splitlines():
            idx,k,w,t,detail=line.split()
            if evt==idx:
                stats=reduce_stream(lines,int(t));evt,lines=next(groups,(None,None))
            else:stats=reduce_stream([],int(t))
            ident=f'{rng.getrandbits(96):024x}';flip=rng.randrange(2)
            row=stats[:]
            if flip:row[:6]=stats[2:4]+stats[:2]+[stats[5],stats[4]]
            features.append([ident]+row)
            link.append([ident,idx,block,k,len(w),t,flip]+stats)
        assert evt is None
assert len(set(v[0] for v in features))==len(features)
with (root/'blind/features.csv').open('w',newline='') as f:
    wr=csv.writer(f);wr.writerow(['code','left_w','left_all','right_w','right_all','up','down']+full[6:])
    wr.writerows(sorted(features))
with (root/'checks/link.csv').open('w',newline='') as f:
    wr=csv.writer(f);wr.writerow(['code','id','block','law','length','T','flip']+full);wr.writerows(link)
print(dict(cases=len(features),same_contact_both_sides=checks,recorded_events=events_count,segments=spans,maximum_absolute_w=largest))

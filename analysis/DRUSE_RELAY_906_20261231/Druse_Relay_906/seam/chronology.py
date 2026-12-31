"""Post-hoc G5 audit at the original 6-unit recording cadence.
Tracks exact endpoint triplets; it cannot exclude gaps or alternate intermediate routes."""
from pathlib import Path
import numpy as np,csv,sys
from collections import defaultdict
from relay import P,OUT,motifs,write
source=Path(sys.argv[1]) if len(sys.argv)>1 else None
file=OUT/'g5_targets.csv';groups=defaultdict(list)
if file.exists():
    for r in csv.DictReader(file.open()):
        if int(r['linked']):groups[(r['tag'],r['sg'],r['dt'])].append(r)
records=[]
for stamp,obs in sorted(groups.items()):
    tag,sg,step=stamp;name='_'.join(stamp)+'.npz'
    saved=P/'frames'/name
    if source and (source/name).exists():
        saved.parent.mkdir(exist_ok=True);np.savez_compressed(saved,X=np.load(source/name)['X'])
    X=np.load(saved)['X']
    assert len(X)==12 and np.array_equal(X[-1],np.load(P/'final'/name)['y'])
    series=[]
    for r in obs:
        for key in ['path','twice_path']:
            if not r[key]:continue
            route=[]
            for t in r[key].split():
                c,a,b=map(int,t.split('/'));route.append((c,min(a,b),max(a,b)))
            series.append((r,key,route))
    subset=sorted({t[0] for r,key,route in series for t in route})
    frames=[set(map(tuple,motifs(x,subset=subset)[0])) for x in X]
    for r,key,route in series:
        def code(q):return ''.join(str(int(t)) for t in q)
        def seq(t):return code([t in frame for frame in frames])
        for j,t in enumerate(route):
            s=seq(t);assert s.endswith('1')
            records.append(dict(tag=tag,sg=sg,dt=step,key=key,target=r['c'],flank1=r['a'],flank2=r['b'],index=j,
              last_index=len(route)-1,c=t[0],a=t[1],b=t[2],present=s,first_t=6*s.find('1'),terminal_start=6*(s.rfind('0')+1)))
if records:
 write('g5_chronology',records)
 for key in ['path','twice_path']:
    a=[r for r in records if r['key']==key and float(r['dt'])==.004]
    roots=[r for r in a if r['index']==0];tips=[r for r in a if r['index']==r['last_index']]
    print(key,'routes',len(roots),'root at start',sum(r['present'][0]=='1' for r in roots),
       'root every frame',sum('0' not in r['present'] for r in roots),'tip at start',sum(r['present'][0]=='1' for r in tips))
else:print('No linked G5 endpoints to trace.')

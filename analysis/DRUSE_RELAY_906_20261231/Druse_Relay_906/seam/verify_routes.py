"""Independent geometrical audit of recorded atom-ID routes, without the graph builder."""
from phase import frame,source,P
import csv,numpy as np
rows=[]
for filename in ['targets','g5_targets']:
 f=P/'out'/(filename+'.csv')
 if not f.exists():continue
 for r in csv.DictReader(f.open()):
    if not int(r['linked']):continue
    for key in ('route','path','twice_path'):
        if not r.get(key):continue
        tr=np.array([list(map(int,t.split('/'))) for t in r[key].split()])
        x,y=source(r['tag'],r.get('sg',''),r.get('dt',''))
        assert np.all(tr[0]<len(x)) and np.all(tr[-1]>=len(x))
        assert int(r['c'])==tr[-1,0] and set(map(int,[r['a'],r['b']]))==set(tr[-1,1:])
        dist=np.linalg.norm(np.diff(y[tr],axis=0),axis=2)
        assert dist.max()<=1.35 and dist[:,0].min()>0
        c,a,b=tr[0]
        _,n,q=frame(x,c)
        n*=np.sign(n@(x[a]-x[c]))
        heights=(y[tr[:,0]]-x[c])@n
        sides=((y[tr[:,1:]]-y[tr[:,0:1]])@n)*[1,-1]
        assert sides.min()>0
        early=np.any(tr<len(x),axis=1)
        rows.append(dict(stage='G5' if r.get('sg') else 'G4',tag=r['tag'],sg=r.get('sg',''),dt=r.get('dt',''),
            c=r['c'],a=r['a'],b=r['b'],d=r['d'],key=key,edges=len(tr)-1,
            cross_labels=int(((tr<len(x)).any(1)&(tr>=len(x)).any(1)).sum()),
            handovers=int(np.sum(early[1:]!=early[:-1])),max_edge=dist.max(),
            min_projected_flank=sides.min(),max_height=abs(heights).max()))
if rows:
 with (P/'out/routes.csv').open('w') as h:
    w=csv.DictWriter(h,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
 for stage in ['G4','G5']:
    for cut in [0,1.4,2.3]:
        rr=[r for r in rows if r['stage']==stage and float(r['d'])>cut and r['dt'] in ('','0.004') and r['key']!='twice_path']
        if rr:
            print(stage,cut,len(rr),'mixed',sum(r['cross_labels']>0 for r in rr),'longest edge',max(r['max_edge'] for r in rr),
                   'max h',max(r['max_height'] for r in rr),'min flank',min(r['min_projected_flank'] for r in rr))

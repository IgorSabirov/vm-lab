from relay import *
import sys,shutil
from collections import defaultdict
path=Path(sys.argv[1]);inventory=defaultdict(list); obs=[]
for p in sorted((P/'in').glob('*.npz')):
 z=np.load(p)
 if 'v' not in z:continue
 tag=p.stem;print(tag,flush=True)
 y=z['y'];keep=z['keep'];m=len(z['x'])
 k=motifs(y[keep],keep)[0]
 r=cKDTree(y[:m]).query(y)[0]
 k=k[r[k].min(axis=1)>2.30]
 for mode,i in [('removed',m),('full',0)]:
    for dt in [.004,.002,.001]:
        X=np.load(path/f'{tag}_{mode}_{dt}.npz')['X']
        ids=np.arange(i,len(y));assert np.array_equal(X[0],y[i:])
        events=[]
        for frame,x in enumerate(X):
            triples=set(map(tuple,motifs(x,ids,k[:,0])[0]))
            events.append([int(tuple(t) in triples) for t in k])
        E=np.array(events)
        assert E[0].all()
        for (c,a,b),e in zip(k,E.T):
            inventory[tag,c,a,b,mode].append(e)
            obs.append(dict(tag=tag,c=c,a=a,b=b,mode=mode,step=dt,seen=e.sum(),first_miss=next((j for j,s in enumerate(e) if not s),''),last=e[-1],sequence=''.join(map(str,e))))
write('persistence',obs)
shutil.copyfile(path/'energy.csv',OUT/'energy.csv')
for mode in ['removed','full']:
 for frame in ('all','last'):
    hits=[key for key,arr in inventory.items() if key[-1]==mode and (np.all(arr) if frame=='all' else np.all(np.array(arr)[:,-1]))]
    print(mode,frame,len(hits),len(set(k[:2] for k in hits)),len(set(k[0] for k in hits)),hits[:5])

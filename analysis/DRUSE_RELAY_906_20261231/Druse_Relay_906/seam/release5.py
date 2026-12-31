"""Targeted G5 survival after physical removal of every G4 atom."""
import csv,sys
import numpy as np
from patch_run import entry
from relay import P,OUT,write,motifs
import md
from scipy.spatial import cKDTree
z=np.load(P/'patch/8.10_-1_0.004.npz')
y=z['X'][-1]; m=len(z['ids'])
stored=OUT/'fresh5.npz'
if '--regenerate' in sys.argv or not stored.exists():
 ids,x,v,g,w,rs=entry(8.1)
 X,V,th=md.run(np.vstack((-x,g)),np.vstack((-v,w)),dt=.004,blocks=275,save=25,warm=250,alpha=.62,temp=.222)
 assert np.array_equal(X,z['X']) and np.array_equal(th,z['th'])
 np.savez_compressed(stored,v=V[-1])
 print('G5 repeated exactly',flush=True)
v=np.load(stored)['v']
T=[tuple(int(r[q]) for q in 'cab') for r in csv.DictReader((OUT/'patch_targets.csv').open()) if r['radius']=='8.1' and r['sign']=='-1' and r['dt']=='0.004' and float(r['d'])>2.30 and r['local']=='1']
assert len(T)==4 and len(set(t[0] for t in T))==3
members=np.unique(T)
obs=[]
for mode,k in [('removed',m),('full',0)]:
 for h in (.004,.002,.001):
    X,V,thermo=md.run(y[k:],v[k:],dt=h,blocks=20,save=1,alpha=0)
    assert len(X)==21 and np.all(thermo[:,1]==1)
    ids=np.arange(k,len(y))
    series=[];overlap=[]
    for j,x in enumerate(X):
        seen=set(map(tuple,motifs(x,ids,subset=members)[0]))
        series.append([int(t in seen) for t in T])
        closest=ids[cKDTree(x).query(x[members-k],k=13)[1][:,1:]]
        if not j:initial=closest
        overlap.append({i:len(set(a)&set(b)) for i,a,b in zip(members,initial,closest)})
    E=np.array(series)
    assert E[0].all()
    for t,e in zip(T,E.T):
        obs.append(dict(mode=mode,dt=h,n=len(ids),c=t[0],a=t[1],b=t[2],seen=e.sum(),sequence=''.join(map(str,e)),
            common_min=min(p[i] for p in overlap for i in t),drift=np.max(abs(thermo[:,5]-thermo[0,4]))/len(ids)))
    print(mode,h,E.sum(0),flush=True)
write('release5',obs)

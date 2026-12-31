"""Direct, independent checks of the 2m100, R=4.8, inverted G5 fingerprint."""
import numpy as np,csv
from phase import P,frame,polar,compare
from scipy.spatial import cKDTree
O=P/'out'
def rows(stem):
 return list(csv.DictReader((O/(stem+'.csv')).open()))
def anchor(t):return int(t['c']),int(t['a']),int(t['b'])
r=next(r for r in rows('patch_targets') if float(r['radius'])==4.8 and int(r['sign'])==-1 and float(r['dt'])==.004 and anchor(r)==(557,373,1498))
z=np.load(P/'patch/4.80_-1_0.004.npz'); X=z['X'];ids=z['ids'];m=len(ids)
assert (ids>=849).all() and m==179
route=np.array([list(map(int,t.split('/'))) for t in r['from_deep_path'].split()])
prior=tuple(ids[route[0]]);prior=(int(prior[0]),*map(int,sorted(prior[1:])))
assert prior==(849,1153,1201)
source=next(r for r in rows('targets') if r['tag']=='2m100' and anchor(r)==prior)
assert int(source['deep']) and int(source['linked'])
old=np.load(P/'in/2m100.npz'); G4=old['y'];previous=len(old['x'])
assert previous==849 and np.array_equal(X[0,:m],-(G4[ids]-G4[ids].mean(0)))
assert np.max(np.linalg.norm(np.diff(X[-1,route],axis=0),axis=2))<1.35
for position,triple,boundary in [(G4,np.array(prior),849),(X[-1],route[-1],m)]:
    # Direct distances to every atom. No crystal classifier enters the shell test.
    distances=np.linalg.norm(position[triple,None]-position,axis=2)
    sites=np.unique(np.argsort(distances,axis=1)[:,:13])
    assert np.min(sites)>=boundary and distances[:,:boundary].min()>1.4
    print('active triple',triple,'depth',distances[:,:boundary].min(),'fresh stencil',len(sites))
root=int(route[0,0]); target=int(route[-1,0])
records=[];X0=X[0]
for j,y in enumerate(X):
    for role,i in enumerate(route[0]):
        def neighbors(x):return np.argsort(np.linalg.norm(x-x[i],axis=1))[1:13]
        original=neighbors(X0[:m]);active=neighbors(y)
        a=X0[original];b=y[original]
        Q=polar((a-a.mean(0)).T@(b-b.mean(0)))
        fit=(a-a.mean(0))@Q+b.mean(0)
        records.append(dict(t=j*6,role='cab'[role],G4_id=ids[i],patch_id=i,
          common12=len(set(original)&set(active)),new12=int((active>=m).sum()),
          local_fit=np.sqrt(np.mean(np.sum((fit-b)**2,axis=1)))))
with (O/'fingerprint.csv').open('w') as h:
 w=csv.DictWriter(h,fieldnames=list(records[0]),lineterminator='\n');w.writeheader();w.writerows(records)
for role in 'cab':print(role,[r['common12'] for r in records if r['role']==role])
for name,base,shell in [('global',X[0,:m],np.arange(m)),('local',X[0,:m],np.argsort(np.linalg.norm(X0[:m]-X0[root],axis=1))[1:13]),
                       ('endpoint',X[-1,:m],np.arange(m))]:
    a=base[shell];b=X[-1,shell]
    T=(base-a.mean(0))@polar((a-a.mean(0)).T@(b-b.mean(0)))+b.mean(0)
    B,n,_=frame(T,root)
    print(name,compare(B,n,X[-1,target]-T[root]))

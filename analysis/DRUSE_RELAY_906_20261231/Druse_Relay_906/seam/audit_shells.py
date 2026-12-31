"""Secondary diagnostics on retained or missing triplets after the old core is removed."""
from relay import *
import sys
path=Path(sys.argv[1])
obs=[]
for row in csv.DictReader((OUT/'persistence.csv').open()):
 if row['mode']!='removed':continue
 tag=row['tag'];dt=float(row['step'])
 m=len(np.load(P/'in'/(tag+'.npz'))['x'])
 T=np.array([int(row[q]) for q in 'cab'])-m
 X=np.load(path/f'{tag}_removed_{dt}.npz')['X']
 # Direct, no KD-tree truncation, distances to all remaining atoms.
 D=np.linalg.norm(X[:,:,None]-X[:,None,T],axis=3).transpose(0,2,1)
 I=np.argsort(D,axis=2)[:,:,1:14]
 for role in range(3):
    ids=I[:,role];d=np.sort(D[:,role],axis=1)
    q=d[:,1:13].mean(1)*(1+np.sqrt(2))/2
    same=(np.sort(ids[:,:12],axis=1)==np.sort(ids[0,:12])).all(1)
    valid=(d[:,12]<=1.35)&(d[:,12]<q)&(d[:,13]>q)
    obs.append(dict(tag=tag,step=dt,c=T[0]+m,a=T[1]+m,b=T[2]+m,role='cab'[role],id=T[role]+m,
       same12=same.sum(),valid12=valid.sum(),d12_max=d[:,12].max(),sep_min=(d[:,13]-q).min(),
       missed_slices=' '.join(str(j) for j,val in enumerate(row['sequence']) if val=='0'),
       invalid_slices=' '.join(map(str,np.flatnonzero(~valid))),
       changed_slices=' '.join(map(str,np.flatnonzero(~same)))))
write('shells',obs)
for r in obs:
 if r['missed_slices'] and r['step']==.001:print(r)
print('unchanged',sum(r['same12']==21 for r in obs),len(obs))

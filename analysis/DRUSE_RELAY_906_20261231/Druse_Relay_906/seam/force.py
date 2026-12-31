"""Cross-check a local Taylor coefficient in the exact continuous LJ ODE.
The derivative is taken at the archived instant, before integration."""
from pathlib import Path
import numpy as np, csv, json
P=Path(__file__).resolve().parent
V8={(q['tag'],q['id']):q for q in json.loads((P/'out/force_v8.json').read_text())}
keys=sorted(set((r['tag'],int(r[k])) for r in csv.DictReader((P/'out/persistence.csv').open()) for k in 'cab'))
assert keys==sorted(V8)
c=2.30;L=c**(-6);shift=24*L*(1-2*L)/c
def F(r):
 d=np.linalg.norm(r,axis=-1)
 q=1/d**6
 g=np.where(d<c,(24*q*(2*q-1)/d+shift)/d,0.)
 return g[...,None]*r
records=[]
for tag in sorted(set(t for t,i in keys)):
 z=np.load(P/'in'/(tag+'.npz'));m=len(z['x']);x=z['y'];v=z['v']
 for t,i in keys:
    if t!=tag:continue
    ds=np.linalg.norm(x[i]-x,axis=1)
    assert ds[:m].min()>c
    j=np.flatnonzero((ds<c)&(ds>0));r=x[i]-x[j]
    D=x[j,None]-x[:m]
    a=-F(D).sum(1)
    oldDist=np.linalg.norm(D,axis=2).min(axis=1)
    ref=V8[tag,i]
    assert int((oldDist<c).sum())==ref['ninter']
    # Directly perturb the force arguments via relative displacements -a.
    errors={}
    for h in (1.e-4,1.e-5,1.e-6):
        assert np.linalg.norm(r+h*a,axis=1).max()<c and np.linalg.norm(r-h*a,axis=1).max()<c
        sensitivity=(F(r-h*a)-F(r+h*a))/(2*h)
        num=sensitivity.sum(0)
        errors['err_'+str(h)]=np.linalg.norm(num-ref['dd'])/ref['x4norm']
    assert max(errors.values())<1.e-4 and errors['err_1e-06']<1.e-6
    inner=np.argsort(ds[j])[:12]
    outer=np.argsort(ds[j])[12:]
    records.append(dict(tag=tag,id=i,d=ds[:m].min(),nn12_min=oldDist[np.argsort(ds[j])[:12]].min(),
      bridges=int((oldDist<c).sum()),x4norm=ref['x4norm'],
      inner12=np.linalg.norm(sensitivity[inner].sum(0)),other=np.linalg.norm(sensitivity[outer].sum(0)),**errors))
with (P/'out/force.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(records[0]),lineterminator='\n');w.writeheader();w.writerows(records)
for key in list(records[0])[2:]:print(key,min(r[key] for r in records),max(r[key] for r in records))

"""Stratify X by the two conserved sets of free bits computed from the input."""
from pathlib import Path
import sys,pandas as pd
from inputs import getsets
root=Path(sys.argv[1])
def both(w):
    z=[int(c,16) for c in w]
    return all(any((x&mask)==bit for x in z) for mask,bit in ((5,1),(10,2),(5,4),(10,8)))
rows=[]
for block,inputs in getsets().items():
    cap={key:both(w) for key,law,w,t,flag in map(str.split,inputs) if law=='X'}
    if not cap:continue
    x=pd.read_csv(root/'stats'/(block+'.csv'))
    x=x[x.id.isin(cap)&(x.K>0)].copy()
    x['both']=x.id.map(cap)
    for b,y in x.groupby('both'):
        r=y[y['T']>0];w=y[y.q==y.complete_v]
        assert (r['T']-r.n+r.merges_T==r.K).all()
        assert (w.wait+w.merges_W==w.U).all()
        rows.append([block,int(b),len(y),len(r),sum(r.R!=0),sum(y.barrier_T>=0),sum(y.barrier_T==-1),len(w),sum(w.signed_drift!=0),sum(y.barrier_W>=0),sum(y.barrier_W==-1),sum(w.q),sum(w.U>0),sum((w.M*w.p>w.K**2)&(w.U>0))])
frame=pd.DataFrame(rows,columns='block both Kpos Tclosed Trawerr Tblock Topen Wclosed Wrawerr Wblock Wopen times Wpositive_pred Wpositive_varied'.split())
frame.to_csv(root/'summary'/'scope.csv',index=False)
total=frame.groupby('both').sum(numeric_only=True)
total.to_csv(root/'summary'/'scope_total.csv')
print(total.to_string())

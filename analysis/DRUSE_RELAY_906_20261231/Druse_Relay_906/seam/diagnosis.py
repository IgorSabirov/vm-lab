"""Post hoc shell diagnostics of the primary central motif in the fragment series."""
from relay import P,write,_local,_polar
import numpy as np
from scipy.spatial import cKDTree
rows=[]
for p in sorted((P/'patch').glob('*.npz')):
 *q,sign,dt=p.stem.split('_')
 z=np.load(p);ids=z['ids'];m=len(ids);X=z['X'];x,y=X[0,:m],X[-1]
 k,ori,rms=_local(y,cKDTree(y),.15,1.35)
 for role,initial in zip('cab',(1260,1473,1606)):
    i=int(np.flatnonzero(ids==initial)[0])
    a=np.argsort(np.linalg.norm(x-x[i],axis=1))[1:13]
    d=np.linalg.norm(y-y[i],axis=1);b=np.argsort(d)[1:13];c=np.argsort(d)[13]
    A=x[a]-x[a].mean(0);B=y[a]-y[a].mean(0)
    err=np.sqrt(np.mean(np.sum((A@_polar(A.T@B)-B)**2,axis=1)))
    rows.append(dict(radius=float(q[0]) if q else 3.70,sign=sign,dt=dt,m=m,role=role,initial=initial,id=i,common12=len(set(a)&set(b)),
                     lost=" ".join(map(str,sorted(set(a)-set(b)))),gained=" ".join(map(str,sorted(set(b)-set(a)))),
                     class_id=k[i],fit12=err,d12=d[b].max(),rc=(1+np.sqrt(2))/2*d[b].mean(),d13=d[c]))
write('diagnosis',rows)

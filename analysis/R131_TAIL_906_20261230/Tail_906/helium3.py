"""Read the fourth reported abundance with no refit. Test the same alpha against a second pair."""
import csv
from pathlib import Path
from functools import lru_cache
import numpy as np
import windows as w
src=Path(__file__).resolve().parent
rows=w.C.read(src/'rv_sense/joint.csv')
reference={(r['src'],r['dst']):float(r['alpha'])for r in rows if r['scheme']=='A' and r['q']=='3200'}
@lru_cache(None)
def evaluate(n,a,q,s,tab):
 k=w.d[n];rates=a*k['spec']+(1-a)*k['electron']
 data=np.empty((8*q+2600,10))
 w.lib.window(None,0.,0.,data.ctypes.data,len(data),None,0)
 z=w.C.solve(n,q=q,scheme=s,table=tab,weak=rates)
 y=data[w.lib.count_y()-1,2:].copy()
 assert np.max(abs(w.analyze(y)[:3]*[1e5,1,1e10]-z[:3]))<1e-10
 return y
out=[];raw=[]
for r in rows:
 a,b=r['src'],r['dst']
 q=int(r['q']);s=r['scheme'];alpha=float(r['alpha'])
 for tab in (['L','R'] if q==3200 and s=='A'else ['L']):
    for label,l,t in [('full',1.,1.),('common',alpha,alpha),('reduced',1.,alpha),('other_fit',1.,next(v for k,v in reference.items()if k!=(a,b)))]:
        v=w.lograt(evaluate(b,t,q,s,tab),evaluate(a,l,q,s,tab))
        if tab=='L' and label in ('full','reduced'):
            assert max(abs(v[:3]-np.array([float(r[('initial_'if label=='full'else 'remaining_')+key])for key in w.C.CH])))<1e-6
        out.append(dict(src=a,dst=b,q=q,scheme=s,table=tab,mode=label,alpha_left=l,alpha_right=t,**w.vec(v),norm3=np.linalg.norm(v[:3]),norm4=np.linalg.norm(v[[0,1,2,7]])))
        for m,u in [(a,l),(b,t)]:
            raw.append(dict(name=m,q=q,scheme=s,table=tab,mode=label,alpha=u,**dict(zip(w.species,evaluate(m,u,q,s,tab)))))
w.write('he3_test',out);w.write('he3_states',raw)

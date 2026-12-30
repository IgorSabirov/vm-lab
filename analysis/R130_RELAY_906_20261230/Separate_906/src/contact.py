"""Reuse the Q7_Order named joint step and its mode B. No intermediate observation."""
from full import *
import gc
dest=Path(sys.argv[1])
def simulate(w,s,L,h):
    a=System(w,L,.5);v=a.init();v0=a.init();out=[]
    for j in range(1,h+1):
        v=a.step(v,s,0);v0=a.step(v0,s,'bare')
        p={x:np.vdot(y,y).real for x,y in v.items()}
        p0={x:np.vdot(y,y).real for x,y in v0.items()}
        assert max(abs(sum(q.values())-1) for q in [p,p0])<1e-10
        select=lambda f:dist(aggregate(p,f),aggregate(p0,f))
        aa=aggregate(p,cyc);bb=aggregate(p0,cyc)
        delta=aa.get('0B7',0)-bb.get('0B7',0)
        out.append([w,s,L,j,len(p),dist(p,p0),select(cyc),select(len),delta,max(abs(sum(q.values())-1) for q in [p,p0])])
    D.cache_clear();return out
law.check_local()
with (dest/'joint.csv').open('w')as f:
    wr=csv.writer(f,lineterminator='\n')
    wr.writerow('word sign L ticks states TV_named TV_mask TV_length delta0B7 max_err_norm'.split())
    for w in ['906','6BD','E79','7BC','B7C']:
        for s in [1,-1]:
            h=9 if w=='906'else 8
            table=[]
            for L in (32,64):
                q=simulate(w,s,L,h);wr.writerows(q);f.flush();table.append(q);gc.collect()
            print(w,s, q[-1][5:9],max(abs(a-b)for r,z in zip(*table)for a,b in zip(r[5:9],z[5:9])),flush=True)
            if w=='906' and s<0:assert abs(q[-1][8]-.005135891357)<1e-10

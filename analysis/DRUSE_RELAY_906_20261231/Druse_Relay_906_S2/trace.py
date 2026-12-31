"""Exploratory look back from the final six centres in the one-sided control."""
from run import *
from observe import reference
from layers import choose,candidates,template,align
import csv
with open(OUT/'results'/'counter_sites.csv') as f:
    groups={int(r['center']):list(map(int,r['sites'].split())) for r in csv.DictReader(f)
       if r['step']=='4' and r['j']=='2' and float(r['time'])==66}
if not groups:
    ex.savecsv(OUT/'results'/'trace.csv',[dict(note='no final motifs in this replay')]);sys.exit()
x,n,ix,c,r=geom('3m');m=len(ix)
X=np.load(OUT/'state/CL4/3m_5_2.npz')['x']
T=reference('3m')
union=sorted(set().union(*groups.values()))
obs=[]
for i,y in enumerate(X):
    Q,d,_=ex.fit(X[0,:m],y[:m])
    w=y@Q+d
    q,A=choose(candidates(w),m=3)
    p=cKDTree(w).query(w[q,None]+template@A)[1]
    full={k-m:set([k-m]+list(j-m)) for k,j in zip(q,p)}
    ns={k-m:a for k,a in zip(q,A)}
    dist=cKDTree(y[:m]).query(y[m:])[0]
    _,_,_,_,_,centers,normal=ex.look(y)
    seedD5=int(sum(centers<m))
    cand_aligned=abs(normal@Q@n)>=np.cos(np.deg2rad(12))
    for k,g in groups.items():
        obs.append(dict(time=i*6,center=k,height=w[k+m]@n,anyD5=int(k+m in centers),
            seed_D5_any=seedD5,seed_D5_oriented=int(sum(cand_aligned&(centers<m))),
            seed_CBABC_any=int(sum(q<m)),seed_CBABC_oriented=int(sum((q<m)&(abs(A[:,2]@n)>=np.cos(np.deg2rad(12))))),
            any_CBABC=int(k in full),shared19=len(full.get(k,set())&set(g)),fixed19=int(set(g)==full.get(k)),
            normal_cos=abs(ns[k][2]@n) if k in ns else '',nearest_donor=dist[k],group_min_donor=min(dist[g]),
            group_in_range=int(sum(dist[g]<2.30)),unique_gas=len(union),union_direct=int(sum(dist[union]<1.35)),union_in_range=int(sum(dist[union]<2.30))))
ex.savecsv(OUT/'results'/'trace.csv',obs)

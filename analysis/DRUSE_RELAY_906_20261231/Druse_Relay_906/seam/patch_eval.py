"""Measure outcomes of the preselected subfragment screen without modifying dynamics."""
import numpy as np
from pathlib import Path
from scipy.spatial import cKDTree
from relay import P,OUT,write,motifs,_polar,chain
from g5 import predict
from patch_run import entry
import csv
known={tuple(int(q[k]) for k in 'cab') for q in csv.DictReader((OUT/'targets.csv').open()) if q['tag']=='2m100' and q['deep']=='1' and q['linked']=='1'}
rows=[];details=[];events=[]
for file in sorted((P/'patch').glob('*.npz')):
 data=np.load(file);*prefix,s,dt=file.stem.split('_');s=int(s);dt=float(dt)
 radius=float(prefix[0]) if prefix else 3.7
 origin,x0,v,g,w,rs=entry(radius)
 m=len(x0)
 X=data['X'];x=X[0,:m]; y=X[-1]
 assert np.array_equal(data['ids'],origin) and np.array_equal(X[0],np.vstack((s*x0,g)))
 K,N,U=motifs(x);k,n,u=motifs(y)
 R=_polar((x-x.mean(0)).T@(y[:m]-y[:m].mean(0)))
 t=y[:m].mean(0)-x.mean(0)@R
 d=cKDTree(y[:m]).query(y)[0][k].min(axis=1)
 young=np.flatnonzero(d>0)
 pri=predict(K,N,U,x,k[young],n[young],u[young],y,R,t)
 exact=np.array([tuple(tt)==(1260,1473,1606) for tt in origin[K]],bool)
 assert exact.sum()==1
 strict=np.array([tuple(tt) in known for tt in origin[K]],bool)
 stamp=dict(radius=radius,sign=s,dt=dt,m=m)
 flags={};sizes={};paths={}
 for name,select in [('all',np.ones(len(K),bool)),('from_deep',strict),('exact',exact)]:
    old,reg,swp,seen,ways=chain(K[select],N[select],U[select],x,k,n,u,y,R,t,d,cut=0)
    sizes[name+'_start']=int(select.sum());sizes[name+'_kept']=len(old)
    flags[name]=seen
    paths[name]=ways
 # Sensitivity to the frame: fit only the old 12 neighbours of the exact source.
 target=int(np.flatnonzero(origin==1260)[0]);guide=np.argsort(np.linalg.norm(x-x[target],axis=1))[1:13]
 xa=x[guide]; ya=y[guide]
 Q=_polar((xa-xa.mean(0)).T@(ya-ya.mean(0)))
 trans=ya.mean(0)-xa.mean(0)@Q
 old,reg,swp,seen,ways=chain(K[exact],N[exact],U[exact],x,k,n,u,y,Q,trans,d,cut=0)
 sizes['local_kept']=len(old);flags['local']=seen;paths['local']=ways
 sizes['shared12']=len(set(guide)&set(np.argsort(np.linalg.norm(y-y[target],axis=1))[1:13]))
 staged=[];search=cKDTree(y)
 for h,j in enumerate(young):
    c,a,b=k[j]
    stencil=np.unique(search.query(y[k[j]],13)[1])
    f=dict(**stamp,c=c,a=a,b=b,d=d[j],old_in_stencil=int((stencil<m).sum()),forecast=int(h in pri[1]),
           inverted=int(h in pri[-1]),**{key:int(j in flags[key]) for key in flags})
    assert f['exact']<=f['from_deep']<=f['all']<=f['forecast']
    for key in ('all','from_deep'):
       f[key+'_path']=' '.join('/'.join(map(str,t)) for t in paths[key][j][0]) if f[key] else ''
       f[key+'_old_ids']='/'.join(map(str,origin[paths[key][j][0][0]])) if f[key] else ''
    f['exact_path']=' '.join('/'.join(map(str,t)) for t in paths['exact'][j][0]) if f['exact'] else ''
    f['local_path']=' '.join('/'.join(map(str,t)) for t in paths['local'][j][0]) if f['local'] else ''
    staged.append(f)
 details+=staged
 for cut in (0.,1.40,2.30):
    e=[q for q in staged if q['d']>cut]
    summary=dict(**stamp,cut=cut,**sizes,n=len(e),centers=len(set(q['c'] for q in e)),
          **{key:len({q['c'] for q in e if q[key]}) for key in ('forecast','inverted','all','from_deep','exact','local')})
    rows.append(summary);print(radius,s,dt,cut,m,sizes['exact_kept'],sizes['local_kept'],len(k),summary['centers'],summary['all'],summary['exact'],summary['local'],flush=True)
 # For one exact descendant per arm follow every intermediate triplet at all stored times.
 pool=[q for q in staged if q['exact'] or q['local'] or q['from_deep']]
 if pool:
    q=max(pool,key=lambda q:q['d'])
    route=[]
    for part in (q['exact_path'] or q['local_path'] or q['from_deep_path']).split():
        i,a,b=map(int,part.split('/'));route.append((i,min(a,b),max(a,b)))
    subset=[z[0] for z in route]
    frames=[set(map(tuple,motifs(a,subset=subset)[0])) for a in X]
    for j,t0 in enumerate(route):
        seq=''.join('1' if t0 in F else '0' for F in frames)
        events.append(dict(**stamp,target=q['c'],index=j,c=t0[0],a=t0[1],b=t0[2],source_ids='/'.join(map(str,origin[list(t0)])) if j==0 else '',present=seq,first_t=6*seq.find('1')))
write('patch_counts',rows)
if details:write('patch_targets',details)
if events:write('patch_events',events)

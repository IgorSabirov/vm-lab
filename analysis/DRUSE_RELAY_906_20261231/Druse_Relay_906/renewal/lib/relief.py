"""External-valley test for connected crystallites. No shape prescribed in MD.
Run python -B code/relief.py from the package root. Requires numpy, scipy.
Only final snapshots of the largest connected component (1.48 sigma) are used.
Two local surface patches touching >=3 distinct cores each, each patch >=3
surface atoms of its grain within 1.50 of one member. A chord spans patch
centroids, distance >=3.3. Thin patch centroids per grain by farthest-point
sampling starting at greatest radius, minimum separation 1.65 and max 10. Search midpoint candidates on a 0.275 grid starting
1.65 from each end; always include the chord midpoint. The score is the
minimum distance of any atom centre to either the continuous 1.10 window
of the chord or the perpendicular ray from its midpoint away from the COM.
Testable gap thresholds 0.90,1.10,1.35,1.65 sigma. 0 means no candidate
or clearance below 0.90. Candidate locations discrete, distance checks exact
to floating-point accuracy. Only a lower bound, not an absence proof.
"""
from pathlib import Path
import csv,re
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from grains import analyze
def largest(x):
    i,j=cKDTree(x).query_pairs(1.48,output_type='ndarray').T
    _,a=connected_components(coo_matrix((np.ones(i.size),(i,j)),(len(x),len(x))),directed=False)
    return np.where(a==np.bincount(a).argmax())[0]
def patches(x,T,z):
    lab=z['grain_id']; groups={}
    for g in z['summary']['grains']:
        if not g['exposed']:continue
        k=g['id']; support={}
        ix=np.where(lab==k)[0]
        for i,nn in zip(ix,T.query_ball_point(x[ix],1.35)):
            for j in nn:
                if z['surface'][j]:support.setdefault(j,set()).add(i)
        pts=[]
        for j in sorted(support):
            members=sorted(support.keys()&set(T.query_ball_point(x[j],1.50)))
            if len(members)>=3 and len(set().union(*(support[m] for m in members)))>=3:
                pts.append(x[members].mean(0))
        if pts:
            pts=np.unique(np.round(pts,10),axis=0)
            chosen=[int(np.linalg.norm(pts,axis=1).argmax())]
            while len(chosen)<10:
                dst=np.linalg.norm(pts[:,None]-pts[chosen],axis=-1).min(1)
                if dst.max()<1.65:break
                chosen.append(int(dst.argmax()))
            groups[k]=pts[chosen]
    return groups
def test(x,T,a,b,best):
    i,j=np.indices((len(a),len(b))).reshape(2,-1)
    p=a[i];q=b[j];v=q-p;d=np.linalg.norm(v,axis=1)
    sel=d>=3.3
    if not sel.any():return None
    p=p[sel];v=v[sel]/d[sel,None];d=d[sel]
    offsets=np.arange(1.65,d.max()-1.64999,.275)
    ii,jj=np.where(offsets[None,:]<=d[:,None]-1.65)
    ids=np.r_[ii,ii,np.arange(len(d))]
    t=np.r_[offsets[jj],d[ii]-offsets[jj],d*.5]
    mid=p[ids]+t[:,None]*v[ids]
    # Distances at three points are upper bounds for the continuous test.
    upper=T.query(mid)[0]
    keep=np.where(upper>=best)[0]
    for side in (-.55,.55):
        upper[keep]=np.minimum(upper[keep],T.query(mid[keep]+v[ids[keep]]*side)[0])
        keep=keep[upper[keep]>=best]
    vec=v[ids[keep]]
    rays=mid[keep]-vec*(mid[keep]*vec).sum(1)[:,None]
    rays/=np.maximum(np.linalg.norm(rays,axis=1,keepdims=True),1e-12)
    for dr in [1.,2.,3.,4.]:
        upper[keep]=np.minimum(upper[keep],T.query(mid[keep]+rays*dr)[0])
        valid=upper[keep]>=best
        keep=keep[valid];rays=rays[valid]
        if len(keep)==0:return None
    out=None
    for k in keep[np.argsort(-upper[keep])]:
        if upper[k]<best:break
        u=ids[k]; m=mid[k]; r=v[u]; h=m-r*(m@r)
        if np.linalg.norm(h)<1e-8:continue
        h/=np.linalg.norm(h)
        delta=x-m
        w=delta-np.clip(delta@r,-.55,.55)[:,None]*r
        y=delta-np.maximum(delta@h,0)[:,None]*h
        c=np.sqrt(min((w*w).sum(1).min(),(y*y).sum(1).min()))
        if c>=best:
            best=c
            out=(c,d[u],t[k],*p[u],*(p[u]+d[u]*r),*m,*h)
    return out
def inspect(f):
    snap=np.load(f); coords=snap['x'][-1];whole=largest(coords)
    x=coords[whole].astype(float); x-=x.mean(0)
    z=analyze(x); T=cKDTree(x); patches_by_id=patches(x,T,z)
    out=np.zeros(19);strict=0.; npair=0
    for pair in z['summary']['pairs']:
        a=pair['i'];b=pair['j']
        if a not in patches_by_id or b not in patches_by_id or pair['angle']<=15:continue
        npair+=1
        nt=pair['twin_error']>5
        val=test(x,T,patches_by_id[a],patches_by_id[b],max(.9,strict if nt else out[0]))
        if val is None:continue
        if nt:strict=max(strict,val[0])
        if val[0]>out[0]:out=np.array([val[0],a,b,pair['angle'],pair['twin_error'],*val[1:]])
    return [f.stem,len(whole),z['summary']['n_distinct_exposed'],npair,strict,*out]
if __name__=='__main__':
    paths=sorted(p for p in Path('data/states').glob('*.npz') if re.fullmatch(r'(?:p[0-3][pm]_(?:twin|vac|perfect|blank)|d[0-3][pm]_(?:twin|vac)_[01]_raw)',p.stem))
    print('cases',len(paths),flush=True)
    with open('data/tables/relief.csv','w') as f:
        w=csv.writer(f);w.writerow('case n distinct_exposed tested_pairs non_twin_gap gap grain1 grain2 angle_deg twin_error_deg span offset ax ay az bx by bz mx my mz nx ny nz'.split())
        for path in paths:
            row=inspect(path);w.writerow(row);f.flush();print(path.stem,*row[4:7],flush=True)

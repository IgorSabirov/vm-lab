"""Secondary diagnostic. Persistent atom IDs in separated exposed domains."""
import numpy as np,itertools
def snapshot(analysis,ids,n):
    # 0 denotes a site outside the exposed FCC domains at this time.
    idmap=np.zeros(n,dtype=int)
    z=analysis['summary'];label=analysis['grain_id']
    exposed=[d['id']for d in z['grains']if d['exposed']]
    idmap[ids]=np.where(np.isin(label,exposed),label,0)
    angles={(r['i'],r['j']):float(r['angle'])for r in z['pairs']}
    return idmap,angles
def tracks(cache,expected=9):
    if len(cache)!=expected:return dict(core1=0,core2=0,min_angle=None,core_count=0)
    arr=np.stack([t[0]for t in cache],axis=1)
    valid=arr.min(1)>0
    sequences,counts=np.unique(arr[valid],axis=0,return_counts=True)
    found=[]
    for i,j in itertools.combinations(range(len(sequences)),2):
        s1,s2=sequences[i],sequences[j]
        if np.any(s1==s2):continue
        angles=[s[1][tuple(sorted([a,b]))]for s,a,b in zip(cache,s1,s2)]
        if min(angles)>15:
            a,b=sorted([int(counts[i]),int(counts[j])])
            found.append((a,b,min(angles)))
    a,b,theta=max(found,default=(0,0,None))
    return dict(core1=b,core2=a,min_angle=theta,core_count=int(valid.sum()))

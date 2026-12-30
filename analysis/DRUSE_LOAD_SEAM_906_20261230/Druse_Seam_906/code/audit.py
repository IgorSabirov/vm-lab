from pathlib import Path
import csv,json,sys
import numpy as np
from scipy.spatial import cKDTree
from episodes import unwrap,record,write
from grains import analyze,_local
BASE=Path(__file__).resolve().parents[1]
def near(x,L,side):
    tree=cKDTree(x%L if L else x,boxsize=L or None)
    d,ix=tree.query(x%L if L else x,k=13)
    cross=(side[:,None]+side[ix[:,1:]]==1)
    n12=cross.sum(axis=1)
    i,j=tree.query_pairs(1.35,output_type='ndarray').T
    ok=(side[i]+side[j]==1)
    pairs=np.sort(np.stack((i[ok],j[ok]),axis=1),axis=1)
    return np.isin(np.arange(len(x)),pairs.ravel()),n12,set(map(tuple,pairs))
def masks(x,L,ranks,side,drop=False):
    kind=np.zeros(len(x),int)
    solo=np.zeros(len(x),int)
    for r in np.flatnonzero(np.bincount(ranks)>=40):
        ids=np.flatnonzero(ranks==r)
        y,wind=unwrap(x[ids],L)
        assert not wind
        kind[ids]=analyze(y)['class_id']
        if drop:
            for a in (0,1):
                b=side[ids]!=1-a
                if b.sum()<14:continue
                u=y[b]
                local=_local(u,cKDTree(u),.15,1.35)[0]
                q=side[ids[b]]==a
                solo[ids[b][q]]=local[q]
    return kind,solo
def test(which):
    with np.load(BASE/'input'/(which+'.npz'))as z:
        x=z['x'];dt=float(z['dt']);L=float(z['cell']);lab=z['lab'][:,0].astype(int)
        ix=np.rint(z['k']*dt/.24).astype(int)
    result,events=record(lab);assert len(events)==1
    ev=events[0]
    if which=='free':assert ev['join'] is None
    s=round(ev['start']/.24);side=lab[s]
    assert np.all(side>=0)
    cutoff=ev['join'] if which!='free' else 50.88
    # Use 0, 0.24 and every stored time before the join. Nine late samples at 4.8 spacing.
    pre=(ix*.24<cutoff-1e-10)
    late=(ix>=480)&(ix%20==0)
    assert late.sum()==9 and ix[late][-1]==640
    k=[];z0=[];touch=[];mix=[];links=[]
    for j,y in zip(ix,x):
        a,b=masks(y,L,lab[j],side,j>=480 and j%20==0)
        g,q,p=near(y,L,side)
        k.append(a);z0.append(b);touch.append(g);mix.append(q);links.append(p)
    k=np.array(k);solo=np.array(z0);touch=np.array(touch);mix=np.array(mix)
    past=(k[pre]>0);late_order=(k[late]>0).all(0)
    fresh=late_order&~past[-1]
    seam=touch[late];mixed=mix[late]>0;new_seam=fresh&seam.all(0)
    strict=new_seam&~past.any(0)
    ever=touch[(ix*.24>=cutoff)&(ix%20==0)].any(0)
    fixed_pairs=set.intersection(*(p for p,j in zip(links,late)if j))
    paired=np.isin(np.arange(len(side)),np.array(list(fixed_pairs),int).ravel())
    assert np.all(~mixed|seam|(k[late]==0))
    ordered_mixed=late_order&mixed.all(0)
    masks_dict=dict(ordered=late_order,global_gain=fresh,gain_end_seam=fresh&seam[-1],
              gain_ever_late_seam=fresh&seam.any(0),gain_ever_post_seam=fresh&ever,
              gain_always_seam=new_seam,gain_same_pair=fresh&paired,gain_mixed=fresh&mixed.all(0),
              seen_at_t0=new_seam&past[0],not_seen_yet=strict,not_seen_whole=fresh&~past.any(0),
              not_seen_mixed=strict&mixed.all(0),mixed_total=ordered_mixed,
              mixed_old_before=ordered_mixed&past[-1],mixed_old_start=ordered_mixed&past[0],
              mixed_no_prior=ordered_mixed&~past.any(0),
              mixed_always_lost_on_removal=ordered_mixed&~(solo[late]>0).any(0),
              gain_always_lost_on_removal=new_seam&~(solo[late]>0).any(0),
              unchanged_type=new_seam&(k[late]==k[late][-1]).all(0))
    out=dict(series=which,dt=dt,split=ev['start'],join=ev['join'],pre_count=int(pre.sum()),last_before=float(ix[pre][-1]*.24),
             **{a:int(b.sum())for a,b in masks_dict.items()})
    if which!='free':
        old=next(r for r in csv.DictReader((BASE/'input'/'seam.csv').open()) if r['series']==which)
        assert out['global_gain']==int(old['late_order_not_before'])and out['ordered']==int(old['late_order'])
    site=[]
    for i in np.flatnonzero(fresh|ordered_mixed):
        site.append(dict(series=which,id0=i,side=side[i],**{a:int(b[i])for a,b in masks_dict.items()},
                    pre_classes=' '.join(map(str,k[pre,i])),late_classes=' '.join(map(str,k[late,i])),
                    late_n12_cross=' '.join(map(str,mix[late,i])),late_masked=' '.join(map(str,solo[late,i]))))
    write(BASE/'tables'/(which+'.csv'),site)
    np.savez_compressed(BASE/'tables'/(which+'.npz'),side=side,t=ix*.24,pre=pre,late=late,classes=k,opposite_removed_late=solo[late],touch=touch,cross12=mix,**masks_dict)
    print(out,flush=True)
    return out
if __name__=='__main__':
    rows=[test(q) for q in ['paths','refine','free']]
    write(BASE/'tables'/'summary.csv',rows)
    for key in ['gain_always_seam','mixed_total','not_seen_yet']:
        a,b=[np.load(BASE/'tables'/(q+'.npz'))[key] for q in ('paths','refine')]
        print(key,'same IDs at both steps',int((a&b).sum()))

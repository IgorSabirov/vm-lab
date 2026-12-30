"""Analyze completed trajectories only. No feedback to the integration."""
import csv, sys, json
import numpy as np
from pathlib import Path
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import breadth_first_order
from observe import ROOT,tags
from grains import analyze
import identity
def write(p,rows):
    p.parent.mkdir(exist_ok=True)
    with p.open('w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
def spans(cond):
    edges=np.flatnonzero(np.diff(np.r_[False,cond,False].astype(int)))
    return [(int(s),int(e-1)) for s,e in edges.reshape(-1,2)]
def t(j):return round(.24*j,2)
def dur(s,e):return t(e-s)
def ratio(lab,ids):
    return (lab[:,ids]==0).mean(axis=1)
def record(lab,frac=.95,hold=20,breakpart=.20):
    n=lab.shape[1];a=(lab==0).sum(1);b=(lab==1).sum(1)
    whole=(a>=n*frac)
    if frac==.99:whole&=(b<40)
    split=(b>=n*breakpart)
    episodes=spans(split)
    raw=[(s,e)for s,e in episodes if e-s>=hold]
    # A break must be followed by an actual merger of its two named sets
    # before a subsequent break can begin a new cycle.
    events=[];after=-1;last_join=None;last_pair=None;last_condition=whole
    for s,e in raw:
        if s<=after:continue
        sets=[lab[s]==g for g in (0,1)]
        r1,r2=[ratio(lab,ids)for ids in sets]
        join=whole&(r1>=.90)&(r2>=.90)&(np.arange(len(a))>e)
        attempts=spans(join)
        kept=[(f,g)for f,g in attempts if g-f>=hold]
        event=dict(start=t(s),first_run_end=t(e),part1=int(a[s]),part2=int(b[s]),
            any_join=t(attempts[0][0]) if attempts else None,
            join=t(kept[0][0])if kept else None,first_join_end=t(kept[0][1])if kept else None,
            retained1=float(r1[kept[0][0]]) if kept else None,retained2=float(r2[kept[0][0]]) if kept else None,
            end1=float(r1[-1]),end2=float(r2[-1]))
        events.append(event);last_pair=sets;last_condition=join;last_join=kept[0][0]if kept else None
        if not kept:break
        after=kept[0][1]
    runs=spans(last_condition)
    tail=next((s for s,e in runs if e==len(a)-1),None)
    nret=sum(ev['join']is not None for ev in events)
    late=bool(tail is not None and tail<=480)
    return dict(raw=len(episodes),confirmed_runs=len(raw),D=len(events),G=nret,
        rebreak=int(len(events)>1),first_D=events[0]['start']if events else None,
        first_G=events[0]['join']if events else None,first_D1=events[0]['part1']if events else None,
        first_D2=events[0]['part2']if events else None,
        latest_whole=t(tail) if tail is not None else None,
        retained_time=dur(tail,len(a)-1)if tail is not None else 0.,held=int(late),
        found=int(bool(events)and late and last_join is not None),
        never_lost=int(whole.all()),min1=int(min(a)),max2=int(max(b)),
        final1=int(a[-1]),final2=int(b[-1]),last38_min=int(min(a[480:])),
        brief=int(bool(episodes)and not raw)),events
def unwrap(x,L):
    if not L:return x-x.mean(0),False
    # Reconstruct contiguous cluster through a spanning tree. Check every edge.
    x=x%L;n=len(x)
    i,j=cKDTree(x,boxsize=L).query_pairs(2.3,output_type='ndarray').T
    g=csr_matrix((np.ones(len(i)),(i,j)),shape=(n,n))
    seq,father=breadth_first_order(g,0,directed=False)
    assert len(seq)==n
    delta=x[seq[1:]]-x[father[seq[1:]]]
    shifts=np.rint(delta/L).astype(int)
    image=np.zeros((n,3),dtype=int)
    for k,q in enumerate(seq[1:]):image[q]=image[father[q]]-shifts[k]
    y=x+L*image
    winding=bool((abs(y[i]-y[j])>L/2).any())
    return y-y.mean(0),winding
def contact(x,L):
    i,j=cKDTree(x%L if L else x,boxsize=L or None).query_pairs(1.35,output_type='ndarray').T
    return i*len(x)+j
def grains_state(x,L,lab,states):
    y,w=unwrap(x[lab==0],L)
    if w:return dict(wound=1,orient=-1,fcc=-1,hcp=-1,ordered=-1)
    st=analyze(y);g=st['summary']
    if states is not None:states.append(identity.snapshot(st,np.flatnonzero(lab==0),len(x)))
    return dict(wound=0,orient=int(g['n_distinct_exposed']),fcc=int(g['fcc']),hcp=int(g['hcp']),
          ordered=(g['fcc']+g['hcp'])/len(y))
def details(path):
    tag=path.stem;group,key,sign=tag.split('_')
    with np.load(path)as z:
        lab=z['lab'];n=lab.shape[2];x=z['x'];idx=np.rint(z['k']*float(z['dt'])/.24).astype(int);L=float(z['cell'])
        cross=z['cross'];T=z['temp'];A=float(z['A'])
    assert lab.shape==(641,2,1672) and len(x)==35
    base=dict(tag=tag,group=group,body=key,sign=sign)
    res={};events=[];sweep=[];obs=[]
    for k,rc in enumerate([2.30,1.48]):
        for frac in (.95,.99,.90):
            row,ev=record(lab[:,k],frac=frac)
            sweep.append(dict(**base,radius=rc,threshold=frac,**row))
            if k==0 and frac==.95:
                res=dict(**base,**row)
                events.extend([dict(tag=tag,cycle=i+1,**e)for i,e in enumerate(ev)])
    assert res
    S0=contact(x[0],L)
    Sm=contact(x[np.where(idx==480)[0][0]],L)
    states=[];always=Sm
    for j,xx in zip(idx,x):
        if j%20 or (j<480 and j%160):continue
        near=contact(xx,L);g=grains_state(xx,L,lab[j,0],states if j>=480 else None)
        if j>=480:always=np.intersect1d(always,near)
        obs.append(dict(tag=tag,t=t(j),**g,mass=int((lab[j,0]==0).sum()),contact0=len(np.intersect1d(S0,near))/len(S0),
             contact115=len(np.intersect1d(Sm,near))/len(Sm),cross=int(cross[j]),kin_T=T[j]))
    late=obs[-9:];assert late[0]['t']==115.2 and late[-1]['t']==153.6
    gr=all(r['orient']>=2 for r in late)
    wt=any(r['wound']for r in obs)
    tracks=identity.tracks(states)
    res.update(**tracks,stable_druse=int(res['held']and gr and tracks['core2']>=12),
       stable_found=int(res['found']and gr and tracks['core2']>=12),
       kept_ids=int(np.all(lab[480:,0]==0,axis=0).sum()),common_edges=len(always)/len(Sm),
       A=A,initial_orient=obs[0]['orient'],end_orient=obs[-1]['orient'],
       end_ordered=obs[-1]['ordered'],late_min_orient=min(r['orient']for r in late),late_multi=sum(r['orient']>=2 for r in late),
       held_druse=int(res['held']and gr),found_druse=int(res['found']and gr),winding=int(wt),
       contact0=obs[-1]['contact0'],contact115=obs[-1]['contact115'],peak_cross=int(max(cross)),
       late_temp=float(np.mean(T[480:])),min_occ=int(min((lab[480:,0]==0).sum(0))))
    for j in [160,320,480,640]:
        res['largest'+str(j//160)]=int((lab[j,0]==0).sum())
    ts=np.stack([(lab[:,k]==l).sum(1)for k in (0,1)for l in (0,1)],axis=1).astype(int)
    return dict(res=res,events=events,sweep=sweep,obs=obs,ts=ts.tolist())
def single(path,dest):
    if dest.is_file():return
    r=details(path);dst=dest.with_suffix('.tmp')
    dst.write_text(json.dumps(r,allow_nan=False));dst.replace(dest)
    print(path.stem,*(r['res'][k]for k in ('D','G','held','held_druse','final1','final2','end_orient')),flush=True)
def merge(folder='paths',out='tables',cache='analyzed'):
    tb=ROOT/out;tb.mkdir(exist_ok=True)
    files=[ROOT/cache/(p.stem+'.json')for p in sorted((ROOT/folder).glob('*.npz')) if '.part' not in p.name]
    obj=[json.loads(p.read_text())for p in files]
    rr=[q['res']for q in obj];write(tb/'cases.csv',rr)
    if folder=='paths':assert set(r['tag']for r in rr)==set(tags())
    for key in ['events','sweep','obs']:
        row=[r for q in obj for r in q[key]]
        if row:write(tb/(key+'.csv'),row)
        else:(tb/(key+'.csv')).write_text('tag,cycle,start,join\n')
    records=[dict(tag=q['res']['tag'],time=t(j),main=a,second=b,core=c,core2=d)for q in obj for j,(a,b,c,d)in enumerate(q['ts'])]
    write(tb/'time.csv',records)
    groups=[]
    for g in sorted(set((r['group'],r['sign'])for r in rr)):
        a=[r for r in rr if (r['group'],r['sign'])==g]
        s=dict(group=g[0],sign=g[1],n=len(a),broken=sum(r['D']>0 for r in a),returned=sum(r['G']>0 for r in a),
            broken_no_return=sum(bool(r['D']) and not r['G'] for r in a),cycles=sum(r['G']for r in a),
            **{key:sum(r[key]for r in a)for key in ['rebreak','found','found_druse','held','held_druse','never_lost','brief','winding','stable_druse','stable_found']})
        groups.append(s);print(s)
    write(tb/'groups.csv',groups)
if __name__=='__main__':
    folder=sys.argv[1]if len(sys.argv)>1 else 'paths'
    cache='analyzed' if folder=='paths' else 'cache_'+folder;root=ROOT/cache;root.mkdir(exist_ok=True)
    if len(sys.argv)>2 and sys.argv[2]=='merge':merge(folder,'tables'if folder=='paths'else 'tables_half',cache)
    elif len(sys.argv)>2:
        p=ROOT/folder/(sys.argv[2]+'.npz');single(p,root/(p.stem+'.json'))
    else:
        for p in sorted((ROOT/folder).glob('*.npz')):
            if '.part' not in p.name:single(p,root/(p.stem+'.json'))

"""Independent, read-only remeasurement of main trajectories, except tables/validation.csv.
Run python code/validate.py [--partial]. Does not import observe or LAMMPS.
"""
from pathlib import Path
import csv
import sys
from itertools import product
import numpy as np
from scipy.spatial.distance import pdist

ROOT = Path(__file__).resolve().parents[1]
CROSS=[]
N = 1672
RC = 2.30
SIDE = 64.
DT = .004
SAMPLE = np.array(sorted(set(range(0,641,20)) | {1,639}))
AXIS = np.array([10.,2.,1.]) / np.sqrt(105.)

def check(value,msg):
    if not value:
        raise ValueError(msg)

def distances(x,cell,offset):
    """Condensed squared distances. Re-evaluate only possible periodic contacts.
    Distances outside the interaction sphere need not be minimum-image distances.
    """
    z=np.remainder(x-offset+.5*cell,cell) if cell else x
    d=pdist(z,metric='sqeuclidean')
    if not cell:
        return d,0
    across=[]
    for p in z.T:
        low=np.flatnonzero(p<=RC)
        high=np.flatnonzero(p>=cell-RC)
        if low.size and high.size:
            a=np.repeat(low,len(high))
            b=np.tile(high,len(low))
            i=np.minimum(a,b); j=np.maximum(a,b)
            idx=(2*len(z)-1-i)*i//2+j-i-1
            delta=np.abs(z[a]-z[b])
            delta=np.minimum(delta,cell-delta)
            d[idx]=np.sum(delta**2,axis=1)
            across.append(idx[d[idx]<=RC**2])
    return d, len(np.unique(np.concatenate(across))) if across else 0

def contacts(d):
    # Expand only the retained entries of the condensed upper triangle.
    idx=np.flatnonzero(d<=RC**2)
    i=np.arange(N)
    offset=i*(2*N-i-1)//2
    a=np.searchsorted(offset,idx,side='right')-1
    b=idx-offset[a]+a+1
    return a,b,d[idx]

def rank(a,b):
    """Breadth-first search on a full Boolean adjacency matrix. Ties use first ID."""
    adj=np.zeros((N,N),bool)
    adj[a,b]=adj[b,a]=True
    left=np.ones(len(adj),bool)
    ids=np.empty(len(adj),int)
    k=0
    while left.any():
        q=np.array([left.argmax()])
        while q.size:
            ids[q]=k
            left[q]=False
            q=np.flatnonzero(left & adj[q].any(0))
        k+=1
    sizes=np.bincount(ids)
    order=np.argsort(-sizes,kind='stable')
    labels=np.empty(k,int)
    labels[order]=np.arange(k)
    return labels[ids],sizes[order]

def energy(d,v):
    r=np.sqrt(d)
    r6=1/(d*d*d)
    u=4.*(r6*(r6-1)-RC**-12+RC**-6)
    # Shift both U and dU/dr to zero at RC.
    u += (r-RC)*24.*(2.*RC**-13-RC**-7)
    return float((np.sum(u)+.5*np.sum(v*v))/len(v))

def kickoff(x,v,dose):
    u=(x-x.mean(0))@AXIS
    a=np.tanh(u/.65)
    unit=(a-a.mean())[:,None]*AXIS
    h=np.sum(unit**2)
    b=np.sum(unit*v)/h
    amp=np.sqrt(b*b+2*len(v)*dose/h)-b if dose else 0.
    return amp,v+amp*unit

def err(z):
    return float(np.max(np.abs(z)))

def examine(tag,f,inp):
    mode,key,sg=tag.split('_')
    cell=SIDE if mode.startswith('box') else 0.
    dose=0. if mode.endswith('0') else .90
    direction=1 if sg=='p' else -1
    x0,v0=inp
    check(x0.shape==v0.shape==(N,3),'input shape')
    offset=.5*(x0.min(0)+x0.max(0)) if cell else np.zeros(3)
    check(str(f['tag'])==tag and float(f['cell'])==cell and float(f['dt'])==DT,'header')
    check(np.array_equal(f['k'],60*SAMPLE),'snapshot times')
    check(err(f['offset']-offset)<1.e-12,'initial translation')
    x=f['x']; v=f['v']; lab=f['lab']
    e=f['energy']; p=f['momentum']; temp=f['temp']; cross=f['cross']
    check(x.shape==v.shape==(35,N,3) and lab.shape==(641,2,N),'shapes')
    check(e.shape==temp.shape==cross.shape==(641,) and p.shape==(641,3),'log shapes')
    check(all(np.isfinite(a).all() for a in (x,v,e,p,temp,lab,cross)),'nonfinite values')
    check(lab.min()>=0 and lab.max()<N and cross.min()>=0 and cross.max()<=N,'index range')
    amp,vafter=kickoff(x0,v0,dose)
    deltaK=.5*np.sum(v[0]**2-v0**2)/N
    row=dict(tag=tag,dose=float(deltaK),dose_err=abs(float(deltaK)-dose),
        profile_err=err(v[0]-direction*vafter),A_err=abs(float(f['A'])-amp),
        x0_err=err(x[0]-x0),image_gap=float(SIDE-np.ptp(x0,axis=0).max()-RC),
        dE_N_max=err(e-e[0]),dE_N_end=float(e[-1]-e[0]),
        dP_max=float(np.linalg.norm(p-p[0],axis=1).max()),
        P0_err=err(p[0]-direction*v0.sum(0)),P_record_err=err(v.sum(1)-p[SAMPLE]),
        T_record_err=err(np.mean((v-v.mean(1,keepdims=True))**2,axis=(1,2))-temp[SAMPLE]),
        COM_err=err(x.mean(1)-x[0].mean(0)-.24*SAMPLE[:,None]*p[0]/N))
    inferred=np.zeros(len(SAMPLE),int)
    if cell:
        images=np.floor((x-offset+cell/2)/cell)
        inferred=np.count_nonzero(np.any(images!=0,axis=2),axis=1)
    # cross records discrete shifts used to unwrap MD coordinates. MD may still
    # report atoms just outside its primary cell until a neighbor list rebuild.
    row['shift_vs_geometric']=err(inferred-cross[SAMPLE])
    row['delayed_frames']=int((inferred!=cross[SAMPLE]).sum())
    row['max_overshoot']=0.
    if row['shift_vs_geometric']:
        with np.load(ROOT/'boundary'/(tag+'.npz'))as z:
            outside=z['physical'];changed=z['changed'];ex=z['raw_out']
            check(outside.shape==changed.shape==ex.shape==(641,),tag)
            check(np.all(abs(outside-cross)<=changed)and np.all(z['far']<=ex+1e-10),tag)
            check(np.all((changed==0)|(ex>0)),tag)
            row['max_overshoot']=float(ex.max())
            check(row['max_overshoot']<=.35/2+1e-10,tag)
        row['image_record_err']=err(inferred-outside[SAMPLE])
    else:
        row['image_record_err']=err(inferred-cross[SAMPLE])
    geo=np.count_nonzero(np.any(((x-offset)<-cell/2)|((x-offset)>=cell/2),axis=2),axis=1) if cell else np.zeros(len(x),int)
    check(np.array_equal(geo,inferred),('geometric counter',tag))
    for j,frame in enumerate(SAMPLE):
        CROSS.append(dict(tag=tag,t=round(float(frame)*.24,2),outside=int(geo[j]),shift_count=int(cross[frame])))

    if not cell:
        check(not cross.any(),'crossing in free space')
    for name,k in [('initial',0),('end',-1)]:
        d,wrapped=distances(x[k],cell,offset)
        a,b,d=contacts(d)
        Ek=energy(d,v[k])
        row['E_N_'+name]=Ek
        row['E_N_err_'+name]=abs(Ek-float(e[k]))
        row['seam_bonds_'+name]=wrapped
        row['min_r_'+name]=float(np.sqrt(d.min()))
        for j,r in enumerate([RC,1.48]):
            mask=d<=r*r
            labels,sizes=rank(a[mask],b[mask])
            prefix=f'{name}_{round(100*r)}_'
            row[prefix+'wrong']=int(np.count_nonzero(labels!=lab[k,j]))
            row[prefix+'largest']=int(sizes[0])
            row[prefix+'count']=len(sizes)
    return row,(x[0].copy(),v[0].copy(),lab[0].copy(),float(e[0]))

def main():
    partial=sys.argv[1:]==['--partial']
    check(partial or len(sys.argv)==1,'usage: validate.py [--partial]')
    keys=['3'+s+''.join(bits) for s in 'mp' for bits in product('01',repeat=3)]
    tags={f'{mode}_{key}_{s}' for mode,key,s in product(('free','box'),keys,'pm')}
    tags.update(f'{mode}_3m000_{s}' for mode,s in product(('free0','box0'),'pm'))
    paths={q.stem:q for q in (ROOT/'paths').glob('*.npz') if not q.name.endswith('.part.npz')}
    check(not set(paths)-tags,'unexpected tag')
    check(partial or set(paths)==tags,('missing paths',sorted(tags-set(paths))))
    if not paths:
        print('0/68 paths available')
        return
    inputs={}
    for k in keys:
        with np.load(ROOT/'input'/(k+'.npz')) as d:
            inputs[k]=(d['x'],d['v'])
    starts={}; rows=[]
    for tag,q in sorted(paths.items()):
        try:
            with np.load(q,allow_pickle=False) as f:
                row,starts[tag]=examine(tag,f,inputs[tag.split('_')[1]])
            rows.append(row)
        except Exception as exc:
            raise ValueError(f'{tag}: {exc}') from exc
    # Absolute tolerances in reduced LJ units. dE/N is a diagnostic threshold
    # for the sampled Verlet drift, not an estimate of trajectory error.
    tol=dict(dose_err=1e-12,profile_err=1e-12,A_err=1e-12,x0_err=1e-12,dE_N_max=2e-3,
        dP_max=1e-8,P0_err=1e-8,P_record_err=1e-8,T_record_err=1e-12,COM_err=1e-8,
        image_record_err=0.,seam_bonds_initial=0.,E_N_err_initial=1e-9,E_N_err_end=1e-9)
    for row in rows:
        tag=row['tag']
        mode,key,sg=tag.split('_')
        x,v,lab,E=starts[tag]
        other=('box' if mode.startswith('free') else 'free')+('0' if mode.endswith('0') else '')
        issues=[k for k,t in tol.items() if not abs(row[k])<=t]
        issues.extend(k for k,z in row.items() if k.endswith('_wrong') and z)
        if not row['image_gap']>0:
            issues.append('initial image gap')
        for kind,name,s in [('geometry',other+'_'+key+'_'+sg,1),('opposite',tag[:-1]+('m' if sg=='p' else 'p'),-1)]:
            if name in starts:
                xx,vv,ll,ee=starts[name]
                z=(err(x-xx),err(v-s*vv),abs(E-ee),int(np.count_nonzero(lab!=ll)))
                if any(not a<=tol0 for a,tol0 in zip(z,[1e-12,1e-12,1e-9,0])):
                    issues.append(kind)
            else:
                z=('','','','')
            for key2,a in zip(('x0_err','v0_err','E0_err','lab0_wrong'),z):
                row[kind+'_'+key2]=a
        row['status']=' '.join(issues) if issues else 'OK'
    with (ROOT/'tables'/'crossings.csv').open('w',newline='')as c:
        wr=csv.DictWriter(c,fieldnames=list(CROSS[0]));wr.writeheader();wr.writerows(CROSS)
    out=ROOT/'tables'/'validation.csv'
    with out.open('w',newline='',encoding='utf-8') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]))
        wr.writeheader();wr.writerows(rows)
    bad=[(r['tag'],r['status']) for r in rows if r['status']!='OK']
    print(f'{len(rows)}/68 paths, flagged {len(bad)}, max sampled |dE|/N {max(r["dE_N_max"] for r in rows):.5g}, |dP| {max(r["dP_max"] for r in rows):.5g}, endpoint E/N residual {max(max(r["E_N_err_initial"],r["E_N_err_end"]) for r in rows):.5g}')
    check(not bad,bad)

if __name__=='__main__':
    main()

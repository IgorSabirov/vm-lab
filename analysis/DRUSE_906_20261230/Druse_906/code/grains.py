"""Local adaptive common-neighbour analysis of finite, unwrapped, nonperiodic LJ clusters.
Inputs in sigma. Strict full-neighbour cores, not a classifier of surface crystal sites.
FCC domains are connected components of orientation-matched first neighbours.
Exposed domains may be twins or nearly parallel fragments, not automatically druses.
"""
import itertools
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

_F = np.array([p for p in itertools.product((-1,0,1),repeat=3) if sum(x*x for x in p)==2])/np.sqrt(2.)
_G = Rotation.create_group('O').as_matrix()
_T = Rotation.from_rotvec(np.array(list(itertools.product((-1,1),repeat=3)))*np.pi/(3*np.sqrt(3))).as_matrix()
_T = (_G[:,None]@_T).reshape(-1,3,3)
def _unit(a):return a/np.maximum(np.linalg.norm(a,axis=-1,keepdims=True),1e-14)
def _ring(n,phi,r,z):
    t=2*np.pi*np.arange(n)/n+phi
    return np.column_stack([r*np.cos(t),r*np.sin(t),z*np.ones(n)])
_H = [np.vstack((_ring(6,0,1,0),_ring(3,phi,1/np.sqrt(3),np.sqrt(2/3)),
                 _ring(3,phi,1/np.sqrt(3),-np.sqrt(2/3)))) for phi in (-np.pi/6,np.pi/6)]
def _polar(a):
    u,_,vt=np.linalg.svd(a)
    u[..., :, -1]*=np.sign(np.linalg.det(u@vt))[...,None]
    return u@vt

def _fit(v,axes,ideal):
    # Match each observed bond to a distinct ideal site, then rotate by least squares.
    ids=((v@axes)@ideal.T).argmax(-1)
    ok=(np.diff(np.sort(ids,axis=1),axis=1)>0).all(1)
    ref=ideal[ids]
    R=_polar(v.transpose(0,2,1)@ref)
    err=np.sqrt(np.sum((v-ref@R.transpose(0,2,1))**2,axis=(1,2))/12)
    return np.where(ok,err,np.inf),R

def _local(x,tree,lim,cut):
    n=len(x)
    kind=np.zeros(n,np.int8); ori=np.full((n,3,3),np.nan); rms=np.full(n,np.inf)
    if n<13:return kind,ori,rms
    d,ii=tree.query(x,k=min(14,n))
    d0=d[:,1:13].mean(1)
    # Absolute ceiling rejects an inflated shell around a sparse centre.
    rc=d0*(1+np.sqrt(2))/2
    ok=(d[:,12]<rc)&(d[:,12]<=cut)&(d0>0)
    if n>=14:ok&=d[:,13]>rc
    ix=np.flatnonzero(ok)
    if not len(ix):return kind,ori,rms
    v=(x[ii[ix,1:13]]-x[ix,None])/d0[ix,None,None]
    dif=v[:,:,None]-v[:,None]
    adj=(np.sum(dif*dif,axis=3)<((1+np.sqrt(2))/2)**2).astype(np.int8)
    adj[:,np.arange(12),np.arange(12)]=0
    # Each bond's common-neighbour subgraph: 4 vertices, 2 edges,
    # chain length 1 (421) or 2 (422), respectively.
    edge=(adj@adj)*adj
    valid=(adj.sum(2)==4)&(edge.sum(2)==4)
    basal=edge.max(2)==2
    for typ,num in ((1,0),(2,6)):
        rows=np.flatnonzero(valid.all(1)&(basal.sum(1)==num))
        if not len(rows):continue
        vv=v[rows]; w=_unit(vv); ia=ix[rows]
        if typ==1:
            # A perpendicular pair of <110> directions gives two <100> axes.
            a=w[:,0]; b=w[np.arange(len(w)),np.abs(w@a[...,None])[:,:,0].argmin(1)]
            u=_unit(a+b); v3=_unit(np.cross(u,a-b))
            axes=np.stack((u,np.cross(v3,u),v3),axis=-1)
            e,R=_fit(vv,axes,_F)
            good=e<=lim
            ori[ia[good]]=R[good]
        else:
            basal_v=w[basal[rows]].reshape(-1,6,3)
            z=np.linalg.svd(basal_v,full_matrices=False)[2][:,-1]
            y=_unit(np.cross(z,basal_v[:,0]))
            axes=np.stack((np.cross(y,z),y,z),axis=-1)
            e=np.minimum(*[_fit(vv,axes,ideal)[0] for ideal in _H])
            good=e<=lim
        kind[ia[good]]=typ; rms[ia]=e
    return kind,ori,rms

def _surface(x,tree,pairs,coord):
    # A finite empty straight path to the outside along the missing-bond direction.
    # A buried single vacancy alone does not make its shell a free surface.
    normal=np.zeros_like(x)
    a,b=pairs.T
    h=_unit(x[a]-x[b]); np.add.at(normal,a,h);np.add.at(normal,b,-h)
    ids=np.flatnonzero((coord<=10)&(coord>0)&(np.linalg.norm(normal,axis=1)>1e-6))
    out=np.zeros(len(x),bool)
    for t in np.arange(1.1,np.linalg.norm(np.ptp(x,axis=0))+1.6,.5):
        if not len(ids):break
        q=x[ids]+t*_unit(normal[ids])
        ids=ids[tree.query(q,distance_upper_bound=1.0)[0]>=1.]
    out[ids]=True
    return out

def _match(rel,g=_G):
    tr=(rel.reshape(-1,9)@g.reshape(-1,9).T)
    return np.degrees(np.arccos(np.clip((tr.max(1)-1)*.5,-1,1))), g[tr.argmax(1)]

def analyze(x,min_size=12,max_angle=10.,max_rms=.15,cutoff=1.35):
    """Returns arrays and JSON-safe summary. Orientation maps cubic columns to lab.
    Labels 1=FCC, 2=HCP, 0=other. Grain ids start at 1, 0 denotes no large FCC grain.
    Surface: <=10 neighbours and clear sampled outward path; exposed grain:
    >=5 such sites touching >=3 different FCC core atoms. Disorientation is modulo
    24 cubic rotations. A twin candidate has a common HCP neighbour and lies
    within 5 deg of a cubic equivalent of a +/-60 deg <111> misorientation.
    """
    x=np.asarray(x,dtype=float)
    tree=cKDTree(x); n=len(x)
    pairs=tree.query_pairs(cutoff,output_type='ndarray')
    coord=np.bincount(pairs.ravel(),minlength=n)
    kind,ori,rms=_local(x,tree,max_rms,cutoff)
    surface=_surface(x,tree,pairs,coord) if n else np.zeros(0,bool)
    labels=np.zeros(n,int)
    info=dict(n=n,fcc=int(sum(kind==1)),hcp=int(sum(kind==2)),surface=int(sum(surface)),
        n_grains=0,n_exposed=0,n_distinct_exposed=0,grains=[],pairs=[])
    result=dict(summary=info,grain_id=labels,class_id=kind,orientation=ori,rms=rms,
                surface=surface,coordination=coord)
    core=np.flatnonzero(kind==1)
    if len(core)<min_size:return result
    i,j=pairs[(kind[pairs]==1).all(1)].T
    theta,_=_match(ori[i].transpose(0,2,1)@ori[j])
    mask=theta<=max_angle
    A=coo_matrix((np.ones(mask.sum()),(i[mask],j[mask])),shape=(n,n))
    _,comp=connected_components(A,directed=False)
    cc,sizes=np.unique(comp[core],return_counts=True)
    means=[]; hsets=[]; exposed=[]
    links=np.vstack((pairs,pairs[:,::-1]))
    for k in np.argsort(-sizes,kind='stable'):
        if sizes[k]<min_size:break
        idx=core[comp[core]==cc[k]]; gid=len(means)+1; labels[idx]=gid
        R=ori[idx]; _,sym=_match(R.transpose(0,2,1)@R[0])
        M=_polar((R@sym).mean(0));means.append(M)
        scatter,_=_match(R.transpose(0,2,1)@M)
        edges=links[labels[links[:,0]]==gid]
        hsets.append(set(edges[kind[edges[:,1]]==2,1]))
        touch=edges[surface[edges[:,1]]]
        s=len(np.unique(touch[:,1])); u=len(np.unique(touch[:,0]))
        reaches=(s>=5 and u>=3)
        info['grains'].append(dict(id=gid,size=len(idx),touch=s,core_touch=u,
            exposed=reaches,rms_mean=float(np.mean(rms[idx])),
            spread90_deg=float(np.percentile(scatter,90)),axes=M.tolist()))
        if reaches:exposed.append(gid)
    retained=[]
    for j,M in enumerate(means):
        keep=j+1 in exposed
        for i in range(j):
            q=means[i].T@M
            angle=float(_match(q)[0][0]);dev=float(_match(q,_T)[0][0])
            bridge=len(hsets[i]&hsets[j])
            info['pairs'].append(dict(i=i+1,j=j+1,angle=angle,twin_error=dev,
                shared_hcp=bridge,twin_candidate=(bridge>0 and dev<=5)))
            if i+1 in retained and angle<=15:keep=False
        if keep:retained.append(j+1)
    info.update(n_grains=len(means),n_exposed=len(exposed),n_distinct_exposed=len(retained))
    return result

if __name__=='__main__':
    # Synthetic calibration of the *analyzer*, not inputs or shapes for MD.
    B=np.array([[1,0,0],[.5,.5*np.sqrt(3),0]])
    t=np.arange(-10,11)
    cell=np.stack(np.meshgrid(t,t),axis=-1).reshape(-1,2)
    for name,seq,expect in [('FCC',[0,1,2]*4+[0],1),('HCP',[0,1]*6+[0],0),
                            ('twin',[0,1,2,0,1,2,0,2,1,0,2,1,0],2)]:
        pts=[]
        for n,p in enumerate(seq):
            X=(cell+p/3)@B+[0,0,np.sqrt(2/3)*(n-6)]
            pts.extend(X[np.linalg.norm(X,axis=1)<5.5])
        pts=np.array(pts)*1.1
        for noise in (0,.035):
            v=pts@Rotation.random(random_state=123).as_matrix()+np.random.default_rng(3).normal(0,noise,pts.shape)
            report=analyze(v)['summary']
            assert report['n_distinct_exposed']==expect
            if name=='HCP':assert report['hcp']>500 and report['fcc']==0
            if name=='twin':assert report['pairs'][0]['twin_candidate']
            print(name,noise,*[report[k] for k in ('n','fcc','hcp','n_distinct_exposed','pairs')])

"""Read paired regrowth. No readout affects dynamics, and zero-target paths retained."""
import sys,csv
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from relay import chain,angle,_polar,motifs,write,P,OUT
from functools import lru_cache
from regrow import initial
initial=lru_cache(maxsize=9)(initial)

def predict(K,N,U,x,k,n,u,y,R,origin):
    # Both sources share the same rotation and translation; candidates
    # differ only by central inversion at the G4 centroid.
    N=N@R;U=R.T@U
    hits={}
    for sign in [1,-1]:
        got={}
        for j,t in enumerate(k):
            dot=N@(sign*n[j])
            ok=(abs(dot)>np.cos(np.deg2rad(12)))&(abs(np.sum((y[t[0]]-origin-sign*x[K[:,0]]@R)*N,axis=1))<.55)
            ii=np.flatnonzero(ok); r=(dot[ii]<0).astype(int)
            a=angle(u[j,r],U[ii,0]);b=angle(u[j,1-r],U[ii,1])
            good=ii[(a<12)&(b<12)]
            if len(good):got[j]=set(tuple(t) for t in K[good])
        hits[sign]=got
    return hits

def main():
 records=[];detail=[];thermo=[]
 known={(r['tag'],int(r['c']),int(r['a']),int(r['b'])):r for r in csv.DictReader((OUT/'targets.csv').open())}
 raw=P/'final';raw.mkdir(exist_ok=True)
 if len(sys.argv)>1:
    for p in sorted(Path(sys.argv[1]).glob('*.npz')):
        z=np.load(p);tag,sg,dt=p.stem.split('_')
        m0,x,v,g,w,seed=initial(P/'in'/(tag+'.npz'))
        assert z['seed']==seed and int(z['old'])==m0
        assert np.array_equal(z['X'][0],np.vstack((int(sg)*x,g)))
        assert np.array_equal(z['V'][0],np.vstack((int(sg)*v,w)))
        np.savez_compressed(raw/p.name,y=z['X'][-1],th=z['th'])
 rows=sorted(raw.glob('*.npz'))
 for p in rows:
    tag,sg,dt=p.stem.split('_');sg=int(sg);dt=float(dt)
    z=np.load(p);y=z['y'];th=z['th'];f=np.load(P/'in'/(tag+'.npz'))
    m0=len(f['x']);x=f['y'][m0:];x=sg*(x-x.mean(0));m=len(x)
    assert len(y)==1672 and th.shape==(275,7) and np.isfinite(y).all()
    stamp=dict(tag=tag,sg=sg,dt=dt)
    thermo.append(dict(**stamp,G4=m,G5=len(y)-m,last_T=th[-1,2]*th[-1,1]**2,
                       max_block_dE_per_atom=max(abs(th[:,4]-th[:,5]))/len(y)))
    K,N,U=motifs(x);k,n,u=motifs(y)
    R=_polar(x.T@(y[:m]-y[:m].mean(0))); trans=y[:m].mean(0)-x.mean(0)@R
    d=cKDTree(y[:m]).query(y)[0][k].min(axis=1)
    ids=np.flatnonzero(d>0)
    pri=predict(K,N,U,x,k[ids],n[ids],u[ids],y,R,trans)
    roots,same,flip,linked,ways=chain(K,N,U,x,k,n,u,y,R,trans,d,cut=0)
    # Repeat with exact matching G3->G4 distal triplets as sole eligible sources.
    old=[known.get((tag,*(t+m0))) for t in K]
    q=np.array([r is not None and int(r['deep'])==1 and int(r['linked'])==1 for r in old],bool)
    rr,_,_,both,routes=chain(K[q],N[q],U[q],x,k,n,u,y,R,trans,d,cut=0)
    search=cKDTree(y)
    obs=[]
    for j,i in enumerate(ids):
        c,a,b=k[i]
        sameway=routes.get(i); path=ways.get(i)
        route=lambda h:' '.join('/'.join(map(str,t))for t in h[0]) if h else ''
        close=np.unique(search.query(y[k[i]],13)[1])
        r=dict(**stamp,c=c,a=a,b=b,d=d[i],old_in_stencil=int((close<m).sum()),
               forecast=int(j in pri[1]),inverted=int(j in pri[-1]),
               registered=int(i in same),linked=int(i in linked),linked_twice=int(i in both),
               path=route(path),twice_path=route(sameway))
        assert not r['registered'] or r['forecast']
        obs.append(r);detail.append(r)
    for cut in [0.,1.4,2.3]:
        v=[r for r in obs if r['d']>cut]
        records.append(dict(**stamp,cut=cut,G4_triples=len(K),old_strict=q.sum(),retained=len(roots),strict_retained=len(rr),
           fresh_triples=len(v),centers=len(set(r['c'] for r in v)),**{key:len(set(r['c'] for r in v if r[key])) for key in ('forecast','inverted','registered','linked','linked_twice')}))
    print(tag,sg,dt,records[-3],flush=True)
 write('g5_counts',records);write('g5_thermo',thermo)
 if detail:write('g5_targets',detail)
if __name__=='__main__': main()

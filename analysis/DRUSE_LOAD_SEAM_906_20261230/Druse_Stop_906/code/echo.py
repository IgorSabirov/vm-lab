"""Raw dynamical echoes of the first ordered body, with a velocity flip only.
All coordinates unwrapped, no fits, resets, thermostat, relabelling, or corrections.
The independent consistency check does not use LAMMPS.
"""
from pathlib import Path
import argparse, csv, hashlib, json
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'echo'
DT=.004
SOURCE='3m000'

def rms(a):
    return float(np.sqrt(np.mean(np.einsum('ij,ij->i',a,a))))

def registered_rms(x,y):
    # Supplementary only. Rigid fit of the main body's fixed labels.
    a=x-x.mean(0)
    b=y-y.mean(0)
    u,_,vt=np.linalg.svd(a.T@b)
    if np.linalg.det(u@vt)<0:u[:,-1]*=-1
    return rms(a@u@vt-b)

def sha(x,v):
    h=hashlib.sha256()
    for a in x,v:
        h.update(np.ascontiguousarray(a,dtype='<f8').tobytes())
    return h.hexdigest()

def cluster(x,r):
    i,j=cKDTree(x).query_pairs(r,output_type='ndarray').T
    g=coo_matrix((np.ones(len(i)),(i,j)),shape=(len(x),len(x)))
    _,labels=connected_components(g,directed=False)
    count=np.bincount(labels)
    order=np.argsort(-count,kind='stable')
    return labels==order[0],int(count[order[0]]),int(count[order[1]]) if len(order)>1 else 0

def contacts(x):
    i,j=cKDTree(x).query_pairs(1.35,output_type='ndarray').T
    return set((i*len(x)+j).tolist())

def csvout(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader(); w.writerows(rows)

def raw_echo(tag,states,anchor):
    from engine import MD
    # states maps elapsed steps on the input branch to (x, v_along_branch).
    x,v=states[anchor]
    m=MD(x,-v,DT)
    t=0
    grid=sorted(set([0,anchor,60]+list(range(1200,anchor+1,1200))+[anchor-s for s in states if 0<=s<=anchor]))
    X=[];V=[];E=[]
    for b in grid:
        if b>t:m.run(b-t)
        X.append(m.get('x')); V.append(m.get('v')); E.append(m.E())
        t=b
    m.close()
    assert sha(X[0],V[0])==sha(x,-v)
    np.savez_compressed(OUT/(tag+'.npz'),x=X,v=V,energy=E,elapsed_steps=grid,anchor=anchor,dt=DT)
    print('tracked',tag,len(X),flush=True)

def read_echo(tag,states,anchor):
    with np.load(OUT/(tag+'.npz')) as z:
        assert float(z['dt'])==DT and int(z['anchor'])==anchor
        X,V,E,B=[z[k] for k in ('x','v','energy','elapsed_steps')]
    assert len(X)==len(V)==len(E)==len(B)
    assert B[0]==0 and B[-1]==anchor and np.all(np.diff(B)>0)
    assert set(anchor-k for k in states if k<=anchor).issubset(B)
    xa,va=states[anchor]
    assert sha(X[0],V[0])==sha(xa,-va)
    assert np.isfinite(X).all() and np.isfinite(V).all()
    before=states[0][0]
    edges=contacts(before)
    refmask,_,_=cluster(before,1.48)
    rows=[];matching=[]
    for x,v,e,b in zip(X,V,E,B):
        mask,n1,n2=cluster(x,2.3)
        h,q1,q2=cluster(x,1.48)
        current=contacts(x)
        common=len(current&edges)
        row=dict(step=int(b),elapsed=round(b*DT,8),target_abs=round((anchor-b)*DT,8),
            n=len(x),largest_230=n1,second_230=n2,largest_148=q1,second_148=q2,
            matched_contacts_t0=common,contacts_t0=len(edges),contacts=len(current),
            retained_t0=common/len(edges),J_t0=common/len(edges|current),
            drift_E_per_atom=(e-E[0])/len(x),
            drift_P=float(np.linalg.norm(v.sum(0)+va.sum(0))),
            drift_COM=float(np.linalg.norm(x.mean(0)-xa.mean(0)+va.mean(0)*b*DT)))
        rows.append(row)
        if anchor-b in states:
            tx,tv=states[anchor-b]
            _,L1,L2=cluster(tx,2.3)
            _,H1,H2=cluster(tx,1.48)
            reference=contacts(tx)
            matching.append(dict(**row,rms_x=rms(x-tx),rms_v=rms(v+tv),
                rms_x_main_t0=rms((x-tx)[refmask]),
                rms_x_main_fit=registered_rms(x[refmask],tx[refmask]),
                J_target=len(current&reference)/len(current|reference),
                ref_largest_230=L1,ref_second_230=L2,ref_largest_148=H1,ref_second_148=H2,
                sha_echo=sha(x,v),sha_target=sha(tx,-tv)))
    assert matching[0]['rms_x']==matching[0]['rms_v']==0
    assert matching[-1]['target_abs']==0
    assert max(r['drift_COM'] for r in rows)<1.e-7
    assert max(r['drift_P'] for r in rows)<1.e-7
    csvout(OUT/(tag+'_frames.csv'),rows)
    csvout(OUT/(tag+'_reference.csv'),matching)
    summary=dict(steps=anchor,n_atoms=len(xa),n_initial_main=int(refmask.sum()),
                 max_drift_E_per_atom=max(abs(r['drift_E_per_atom']) for r in rows),
                 max_drift_P=max(r['drift_P'] for r in rows),
                 max_drift_COM=max(r['drift_COM'] for r in rows),
                 first_sample_over_0p1=next((r['elapsed'] for r in matching if r['rms_x']>.1),None),
                 checkpoints=[{k:r[k]for k in ('elapsed','target_abs','rms_x','rms_v','J_target')}for r in matching],
                 returned=matching[-1])
    return summary

def load_input(sign):
    p=ROOT/'paths'/f'free_{SOURCE}_{sign}.npz'
    with np.load(p) as z:
        assert float(z['dt'])==DT and float(z['cell'])==0.
        X,V,B=z['x'],z['v'],z['k']
    assert len(X)==len(V)==len(B)
    assert X.shape==V.shape==(len(B),1672,3)
    assert np.all(np.diff(B)>0)
    assert {0,1200,9600,19200,28800,33600,37200,38340,38400}.issubset(B)
    return {int(k):(x,v)for k,x,v in zip(B,X,V)}

def main(mode):
    OUT.mkdir(parents=True,exist_ok=True)
    base={}
    paths={sign:load_input(sign) for sign in ('p','m')}
    x0,v0=paths['p'][0]
    assert sha(x0,-v0)==sha(*paths['m'][0])
    print('velocity-paired input confirmed',flush=True)
    for length,anchor in [('short',1200),('long',38400)]:
        for sign,states in paths.items():
            name=f'{SOURCE}_{sign}_{length}'
            if mode=='all':raw_echo(name,states,anchor)
            data=read_echo(name,states,anchor)
            base[name]=data
            print(name,data['first_sample_over_0p1'],data['returned'],flush=True)
    (OUT/'summary.json').write_text(json.dumps(base,indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=['all','check'],nargs='?',default='all')
    main(p.parse_args().mode)


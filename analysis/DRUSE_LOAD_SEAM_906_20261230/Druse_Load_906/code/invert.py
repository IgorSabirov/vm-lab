"""Round-trip numerical experiment with LAMMPS. Run python code/invert.py --help.
The independent decoder reads only files inside inverse/<case>/packet.
No body coordinates from intermediate frames are passed to the decoder.
Reference trajectories for controls live temporarily in memory.
"""
from pathlib import Path
import time, hashlib, argparse, json, csv
import numpy as np

BASE = Path(__file__).resolve().parents[1]
DT, N = .004, 60

def dump(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2)+'\n')

def load(path):
    return json.loads(path.read_text())

def csvout(path, rows):
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)

def digest(s):
    h=hashlib.sha256()
    for a in s:
        h.update(np.ascontiguousarray(a,dtype='<f8').tobytes())
    return h.hexdigest()

def rms(q):
    return float(np.sqrt(np.mean((q*q).sum(axis=1))))

def delta(a,b):
    # Difference in encodings, not in arithmetical values.
    assert np.all(np.isfinite(a)) and np.max(np.abs(a-b)) < 1e-8
    assert np.array_equal(np.signbit(a),np.signbit(b))
    return a.view(np.int64)-b.view(np.int64)

def compact(c):
    maxval = np.max(np.abs(c))
    for tp in (np.int8,np.int16,np.int32,np.int64):
        if maxval<=np.iinfo(tp).max:
            return c.astype(tp)
    raise ArithmeticError('correction too large')

def fix(b,c):
    return (b.view(np.int64)+c.astype(np.int64)).view(np.float64)

def undo(v,f):
    if f==1.: return v
    a=v.mean(0)
    return a+(v-a)/f

def backward_block(s,f):
    from engine import MD
    m=MD(s[0],-undo(s[1],f),DT)
    m.run(N)
    z=(m.get('x'),-m.get('v'))
    m.close()
    return z

def stage(tag,packet,start,end,facs,errors):
    """Forward replay and one-step-back test for every 0.24 time unit."""
    t0=time.perf_counter()
    from engine import MD
    m=MD(*start,DT)
    states=[start]
    records=[]
    for k,f in enumerate(facs):
        m.run(N)
        x,v=m.get('x'),m.get('v')
        if f!=1.:
            c=v.mean(0)
            v=c+(v-c)*f
            m.set('v',v)
        predicted=backward_block((x,v),f)
        ex,ev=states[-1]
        d=np.stack([delta(ex,predicted[0]),delta(ev,predicted[1])])
        records.append(d)
        errors.append(dict(tag=tag,block=k+1,rms_x=rms(predicted[0]-ex),
            rms_v=rms(predicted[1]-ev),max_x=float(abs(predicted[0]-ex).max()),
            max_v=float(abs(predicted[1]-ev).max()),nz=int(np.count_nonzero(d)),total=d.size))
        states.append((x,v))
    m.close()
    assert digest(end)==digest(states[-1]), (tag,digest(end),digest(states[-1]))
    np.savez_compressed(packet/(tag+'.npz'),fac=facs,d=compact(np.asarray(records)))
    print(tag,'forward reproduced and inverse encoded',round(time.perf_counter()-t0,2),flush=True)
    return states

def control(tag,states,facs,mode,table,start=None,prior=0.):
    """Never reset the current state. Run the entire NVE stage and stop thermal reversal after the first RMS failure >0.1."""
    x,v=states[-1] if start is None else start
    from engine import MD
    m=MD(x,-v,DT)
    valid=True
    for j,f in enumerate(facs[::-1],start=1):
        if f!=1. and mode!='negate':
            m.set('v',undo(m.get('v'),f))
        m.run(N)
        x,v=m.get('x'),-m.get('v')
        ex,ev=states[-1-j]
        err=rms(x-ex)
        table.append(dict(tag=tag,mode=mode,stage_t=round(j*DT*N,8),
            elapsed=round(prior+j*DT*N,8),rms_x=err,rms_v=rms(v-ev)))
        if err>.1:
            valid=False
            if tag!="hit":break
    m.close()
    return (x,v) if valid else None

def leftover(z,keep):
    rest=np.ones(len(z[0]),bool)
    rest[keep]=False
    return np.stack([a[rest] for a in z])

def join(z,keep,rest):
    n=len(keep)+rest.shape[1]
    drop=np.ones(n,bool)
    drop[keep]=False
    state=np.empty((2,n,3))
    state[:,drop]=rest
    state[:,keep]=np.stack(z)
    return tuple(state)

def unstage(tag,pkt,z):
    with np.load(pkt/(tag+'.npz')) as f:
        fac=f['fac']
        d=f['d']
    h=[digest(z)]
    states=[z] if tag=="hit" else []
    for a,c in zip(fac[::-1],d[::-1]):
        b=backward_block(z,a)
        z=(fix(b[0],c[0]),fix(b[1],c[1]))
        h.append(digest(z))
        if tag=="hit":states.append(z)
    print('decoded',tag,flush=True)
    return z,h,states


AXIS=np.array([1.,.2,.1])
AXIS/=np.linalg.norm(AXIS)

def impulse(states,body_x,reverse=False):
    """Axial exchange between fixed atom labels defined before the impact.
    In inverse mode states are ordered end-to-start. Flip the velocity
    convention for physical time-reversed momenta. The impulse is even.
    """
    mask=(body_x-body_x.mean(0))@AXIS>0
    mu=mask.sum()*(~mask).sum()/len(mask)
    q=[]
    for xx,v in states:
        w=-v if reverse else v
        q.append(float(mu*((w[mask].mean(0)-w[~mask].mean(0))@AXIS)))
    return np.diff(q).tolist()

def encode(dest,name):
    from engine import comps
    idx,sign,dose=name.split('_')
    assert sign=='p'
    pkt=dest/'packet'
    pkt.mkdir(exist_ok=True,parents=True)
    with np.load(BASE/'starts'/f'{idx}.npz') as z:
        start=z['gx'],z['gv']
        full=z['fx'],z['fv']
        keep=z['keep']
        fac=z['fac']
        body=z['x'],z['v']
    assert np.array_equal(keep,comps(full[0],1.48)[0])
    assert digest(body)==digest(tuple(a[keep] for a in full))
    assert len(fac)==275 and min(fac)>0
    with np.load(BASE/('alternative' if name.endswith('_075') else 'cases')/f'{name}.npz') as z:
        assert float(z['step'])==DT
        dv=z['dv']
        expected=np.diff(z['P'])
        end=z['bx'],z['bv']
        if 'x' in z and 'v' in z and z['x'].ndim==2:
            assert digest(body)==digest((z['x'],z['v']))
    after=body[0],body[1]+dv
    d=compact(delta(body[1],after[1]-dv))
    rest=leftover(full,keep)
    np.savez_compressed(pkt/'interface.npz',keep=keep,rest=rest,dv=dv,d=d)
    np.savez_compressed(pkt/'end.npz',x=end[0],v=end[1])
    errors=[];controls=[]
    hitf=np.ones(160)
    hits=stage('hit',pkt,after,end,hitf,errors)
    assert np.array_equal(expected,impulse(hits,body[0]))
    z=control('hit',hits,hitf,'negate',controls)
    grow=stage('growth',pkt,start,full,fac,errors)
    for mode in ('negate','undo_heat'):
        control('growth',grow,fac,mode,controls)
    # Continue from the terminal state only if the hit stayed in tolerance.
    # Otherwise its first failure already defines the joint-control horizon.
    if z is not None:
        merged=join((z[0],z[1]-dv),keep,rest)
        for mode in ('negate','undo_heat'):
            control('growth_from_end',grow,fac,mode,controls,merged,38.4)
    ref=dict(name=name,body=digest(body),growth=list(map(digest,grow)),hit=list(map(digest,hits)),
             impulse=impulse(hits,body[0]),atoms=len(keep),outside=len(rest[0]),dt=DT,steps=N)
    dump(dest/'reference.json',ref)
    csvout(dest/'blocks.csv',errors)
    csvout(dest/'controls.csv',controls)
    print('encoder finished',name,flush=True)

def decode(pkt):
    """No access to source trajectories, growth, case, hashes or method outcomes."""
    with np.load(pkt/'end.npz') as f:
        z=f['x'],f['v']
    (x,v),hh,states=unstage('hit',pkt,z)
    with np.load(pkt/'interface.npz') as f:
        body=x,fix(v-f['dv'],f['d'])
        merged=join(body,f['keep'],f['rest'])
    gas,hg,_=unstage('growth',pkt,merged)
    return dict(body=digest(body),hit=hh,growth=hg,impulse=impulse(states,x,True))

def check(dest):
    ref=load(dest/'reference.json')
    out=load(dest/'decoded.json')
    assert ref['dt']==DT and ref['steps']==N
    assert ref['body']==out['body']
    pkt=dest/'packet'
    with (dest/'blocks.csv').open() as f:
        errors=list(csv.DictReader(f))
    with (dest/'controls.csv').open() as f:
        controls=list(csv.DictReader(f))
    assert len(errors)==435
    for tag,L in [('hit',160),('growth',275)]:
        assert len(ref[tag])==L+1 and ref[tag]==out[tag][::-1],tag
        with np.load(pkt/(tag+'.npz')) as f:
            e=[r for r in errors if r['tag']==tag]
            assert len(e)==L==len(f['d']) and sum(int(r['total']) for r in e)==f['d'].size
            assert sum(int(r['nz']) for r in e)==np.count_nonzero(f['d'])
    with np.load(pkt/'interface.npz') as f:
        assert len(f['keep'])==ref['atoms'] and f['rest'].shape[1]==ref['outside']
        kick_nz=int(np.count_nonzero(f['d']))
        kick_total=f['d'].size
    first={}
    for r in controls:
        tag=r['tag']+'/'+r['mode']
        if float(r['rms_x'])>.1 and tag not in first:
            first[tag]=float(r['elapsed'])
    fwd,back=np.array(ref['impulse']),np.array(out['impulse'][::-1])
    assert len(fwd)==160 and np.array_equal(fwd,back)
    csvout(dest/'impulse.csv',[
       dict(fwd_end=round(DT*N*(k+1),8),back_end=round(DT*N*(160-k),8),
            impulse_fwd=a,impulse_back=b,difference=a-b)
       for k,(a,b) in enumerate(zip(fwd,back))])
    last=[r for r in controls if r['tag']=='hit'][-1]
    assert float(last['elapsed'])==38.4
    summary=dict(name=ref['name'],atoms=ref['atoms'],outside=ref['outside'],
        checks=len(ref['hit'])+len(ref['growth']),hit_checks=len(ref['hit']),
        growth_checks=len(ref['growth']),body_matched=True,steps_each_way=N*len(errors),
        dynamics_nz=sum(int(r['nz']) for r in errors),dynamics_total=sum(int(r['total']) for r in errors),
        kick_nz=kick_nz,kick_total=kick_total,
        worst_block_x=max(float(r['max_x']) for r in errors),worst_block_v=max(float(r['max_v']) for r in errors),
        first_over_0p1=first,rms_unassisted_hit_end=float(last['rms_x']),
        impulse_matches=len(fwd),impulse_max_abs_diff=float(np.max(abs(fwd-back))),
        packet_bytes=sum(f.stat().st_size for f in pkt.glob('*.npz')))
    dump(dest/'summary.json',summary)
    print(json.dumps(summary,indent=2),flush=True)

def free_metrics(x,orig):
    from scipy.spatial import cKDTree
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    i,j=orig
    S=float(np.mean(np.linalg.norm(x[i]-x[j],axis=1)<=1.35))
    tree=cKDTree(x)
    def parts(r):
        a,b=tree.query_pairs(r,output_type='ndarray').T
        matrix=coo_matrix((np.ones(len(a)),(a,b)),shape=(len(x),len(x)))
        _,lab=connected_components(matrix,directed=False)
        sizes=np.sort(np.bincount(lab))[::-1]
        return int(sizes[0]),int(sizes[1]) if len(sizes)>1 else 0
    b,s=parts(2.30)
    q,f=parts(1.48)
    return dict(big=b,second=s,core=q,core2=f,S=S)

def free_inputs(name):
    with np.load(BASE/('alternative' if name.endswith('_075') else 'cases')/f'{name}.npz') as z:
        x=z['bx'];v=z['bv'];dv=z['dv']
    with np.load(BASE/'starts'/(name.split('_')[0]+'.npz')) as z:
        y=z['x'];w=z['v']+dv
    from scipy.spatial import cKDTree
    return x,v,y,w,cKDTree(y).query_pairs(1.35,output_type='ndarray').T

def free(dest,name):
    """Separate control for the macroscopic state after a bare velocity reversal."""
    from engine import MD
    x,v,y,w,orig=free_inputs(name)
    m=MD(x,-v,DT)
    rows=[]
    for k in range(161):
        if k:m.run(N)
        q=m.get('x')
        rows.append(dict(k=k,t=round(DT*N*k,8),**free_metrics(q,orig)))
    u=m.get('v');m.close()
    csvout(dest/'free.csv',rows)
    np.savez_compressed(dest/'free_end.npz',x=q,v=u)
    freecheck(dest,name)

def freecheck(dest,name):
    x,v,y,w,orig=free_inputs(name)
    with np.load(dest/'free_end.npz') as z:
        q=z['x'];u=z['v']
    with (dest/'free.csv').open() as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==161
    for j,row in enumerate(rows):
        assert int(row['k'])==j and float(row['t'])==round(DT*N*j,8)
    for row,pos in [(rows[0],x),(rows[-1],q)]:
        for key,value in free_metrics(pos,orig).items():
            assert float(row[key])==value
    with (dest/'controls.csv').open() as f:
        last=[r for r in csv.DictReader(f) if r['tag']=='hit'][-1]
    # The entire no-correction control was rerun from the terminal body.
    assert rms(q-y)==float(last['rms_x']) and rms(u+w)==float(last['rms_v'])
    def joined(row,key='big',sec='second'):
        return int(row[key])>=.99*len(y) and int(row[sec])<40
    def analyze(key,sec):
        times=[float(row['t']) for row in rows if joined(row,key,sec)]
        failures=[float(row['t']) for row in rows if not joined(row,key,sec)]
        return dict(first=times[0] if len(times) else None,
                    through_end_from=(0. if not failures else
                        round(failures[-1]+DT*N,8) if joined(rows[-1],key,sec) else None),
                    intact_frames=len(times))
    d=dict(name=name,n=len(y),big=analyze('big','second'),core=analyze('core','core2'),
        final=free_metrics(q,orig),initial=free_metrics(x,orig),rms_x=rms(q-y),rms_v=rms(u+w))
    from grains import analyze
    keys=('n_grains','n_distinct_exposed','fcc','hcp')
    for key,data in [('before_hit',y),('after_hit',x),('after_return',q)]:
        obs=analyze(data)['summary']
        d[key]={k:int(obs[k]) for k in keys}
    if d['initial']['second']>=40:
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        from scipy.spatial import cKDTree
        i,j=cKDTree(x).query_pairs(2.30,output_type='ndarray').T
        mat=coo_matrix((np.ones(len(i)),(i,j)),shape=(len(x),len(x)))
        _,lab=connected_components(mat,directed=False)
        d['fragment_classes']=[]
        for k in np.argsort(-np.bincount(lab),kind='stable'):
            part=x[lab==k]
            if len(part)<40:break
            obs=analyze(part)['summary']
            d['fragment_classes'].append({t:int(obs[t]) for t in ('n',)+keys})
    dump(dest/'free_summary.json',d)
    print(json.dumps(d,indent=2),flush=True)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('name',help='Case stem, e.g. 00_p_090')
    a.add_argument('mode',choices=['all','encode','decode','check','free','freecheck'],nargs='?',default='all')
    a.add_argument('--out',type=Path)
    p=a.parse_args()
    dest=p.out or BASE/'inverse'/p.name
    if p.mode in ('all','encode'):encode(dest,p.name)
    if p.mode in ('all','decode'):dump(dest/'decoded.json',decode(dest/'packet'))
    if p.mode in ('all','check'):check(dest)
    if p.mode in ('all','free'):free(dest,p.name)
    if p.mode=='freecheck':freecheck(dest,p.name)

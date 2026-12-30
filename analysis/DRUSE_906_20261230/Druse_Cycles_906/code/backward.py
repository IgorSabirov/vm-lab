"""Round-trip numerical experiment with LAMMPS. Run python code/backward.py --help.
The independent decoder reads only files inside reverse/<root>/packet.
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
    """Run until first positional RMS failure >0.1 or stage exhaustion. No resets."""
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
            break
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

def embed(skip,cur,packet,tag):
    """Store outgoing particles, indices, rigid translations and rounding terms."""
    from engine import comps
    ix=cur['ix']
    post=skip['bx'],skip['bv']
    full=cur['fx'],cur['fv']
    keep=cur['keep']
    assert np.array_equal(ix,comps(post[0],2.3)[0])
    retained=tuple(a[ix] for a in post)
    seed=tuple(cur[k][:len(ix)] for k in ('gx','gv'))
    shift=np.stack([a.mean(0) for a in retained])
    assert digest(seed)==digest(tuple(a-c for a,c in zip(retained,shift)))
    assert digest((cur['x'],cur['v']))==digest(tuple(a[keep] for a in full))
    corr=compact(np.stack([delta(a,b+c) for a,b,c in zip(retained,seed,shift)]))
    rest=leftover(post,ix)
    out=leftover(full,keep)
    np.savez_compressed(packet/(tag+'_maps.npz'),ix=ix,shift=shift,corr=corr,rest=rest,
                        keep=keep,out=out)
    return dict(name=tag,seed=len(ix),bath=len(cur['gx'])-len(ix),
        off_line=len(rest[0]),outside_body=len(out[0]),body=len(keep),
        shift_nz=int(np.count_nonzero(corr)),shift_total=corr.size)

def getrow(name,wait):
    path=BASE/'data'/name/'run.npz'
    for j in range(wait+1):
        if path.is_file():
            try:
                with np.load(path,allow_pickle=False) as d:
                    return {k:d[k] for k in ('x','v','dv','bx','bv','ix','keep','gx','gv','fx','fv','fac') if k in d}
            except Exception:
                if j==wait: raise
        if j!=wait:
            time.sleep(1)
    raise FileNotFoundError(path)

def encode(dest,root,depth,wait):
    pkt=dest/'packet'
    pkt.mkdir(exist_ok=True,parents=True)
    ref={'phases':{},'bodies':{},'baths':{}}
    errors=[];controls=[];maps=[]
    prev=None
    for k in range(depth+1):
        node=root+'0'*k
        print('waiting for',node,flush=True)
        cur=getrow(node,wait)
        body=cur['x'],cur['v']
        ref['bodies'][node]=digest(body)
        if k>0:
            gt='grow'+str(k)
            maps.append(embed(prev,cur,pkt,gt))
            nf=len(cur['ix'])
            ref['baths'][node]=digest((cur['gx'][nf:],cur['gv'][nf:]))
            fac=cur['fac']
            assert fac.shape==(275,) and np.min(fac)>0
            gst=stage(gt,pkt,(cur['gx'],cur['gv']),(cur['fx'],cur['fv']),fac,errors)
            ref['phases'][gt]=list(map(digest,gst))
            for mode in ('negate','undo_heat'):
                control(gt,gst,fac,mode,controls)
        ht='hit'+str(k)
        after=(cur['x'],cur['v']+cur['dv'])
        kickerr=compact(delta(cur['v'],after[1]-cur['dv']))
        np.savez_compressed(pkt/(ht+'_kick.npz'),dv=cur['dv'],d=kickerr)
        ref.setdefault('kick',{})[node]=dict(total=kickerr.size,nz=int(np.count_nonzero(kickerr)))
        hits=stage(ht,pkt,after,(cur['bx'],cur['bv']),np.ones(40),errors)
        ref['phases'][ht]=list(map(digest,hits))
        z=control(ht,hits,np.ones(40),'negate',controls)
        if k==depth:
            np.savez_compressed(pkt/'end.npz',x=cur['bx'],v=cur['bv'])
            if z is not None and k>0:
                # Uninterrupted test from the terminal shards into the last growth.
                a,b=z[0],z[1]-cur['dv']
                keep=cur['keep']
                full=join((a,b),keep,leftover((cur['fx'],cur['fv']),keep))
                for mode in ('negate','undo_heat'):
                    control(gt+'_from_end',gst,fac,mode,controls,full,9.6)
        prev=cur
        dump(dest/'reference.json',ref)
        csvout(dest/'controls.csv',controls)
        csvout(dest/'blocks.csv',errors)
        dump(dest/'maps.json',maps)
    dump(pkt/'chain.json',{'root':root,'depth':depth,'dt':DT,'steps':N})
    print('encoder finished',root,flush=True)

def unstage(tag,pkt,z):
    with np.load(pkt/(tag+'.npz')) as f:
        fac=f['fac']
        d=f['d']
    h=[digest(z)]
    for a,c in zip(fac[::-1],d[::-1]):
        b=backward_block(z,a)
        z=(fix(b[0],c[0]),fix(b[1],c[1]))
        h.append(digest(z))
    print('decoded',tag,flush=True)
    return z,h

def decode(pkt):
    """Numerical inverse. No access to data/, input/, forward hashes or trajectories."""
    meta=load(pkt/'chain.json')
    assert meta['dt']==DT and meta['steps']==N
    with np.load(pkt/'end.npz') as f:
        z=(f['x'],f['v'])
    result={'phases':{},'bodies':{},'baths':{}}
    for k in reversed(range(meta['depth']+1)):
        node=meta['root']+'0'*k
        ht='hit'+str(k)
        (x,v),h=unstage(ht,pkt,z)
        result['phases'][ht]=h
        with np.load(pkt/(ht+'_kick.npz')) as f:
            z=(x,fix(v-f['dv'],f['d']))
        result['bodies'][node]=digest(z)
        if k>0:
            gt='grow'+str(k)
            with np.load(pkt/(gt+'_maps.npz')) as f:
                full=join(z,f['keep'],f['out'])
                grow,h=unstage(gt,pkt,full)
                result['phases'][gt]=h
                nf=len(f['ix'])
                result['baths'][node]=digest(tuple(a[nf:] for a in grow))
                seed=tuple(fix(a[:nf]+c,d) for a,c,d in zip(grow,f['shift'],f['corr']))
                z=join(seed,f['ix'],f['rest'])
    return result

def check(dest):
    ref=load(dest/'reference.json')
    inverse=load(dest/'decoded.json')
    for key in ('bodies','baths'):
        assert ref[key]==inverse[key], key
    ph=ref['phases']
    assert set(ph)==set(inverse['phases'])
    for k in ph:
        assert ph[k]==inverse['phases'][k][::-1],k
    with (dest/'blocks.csv').open() as f:
        errors=list(csv.DictReader(f))
    with (dest/'controls.csv').open() as f:
        controls=list(csv.DictReader(f))
    last={r['tag']+'/'+r['mode']:r for r in controls}
    maps=load(dest/'maps.json')
    pkt=dest/'packet'
    assert sum(len(v)-1 for v in ph.values())==len(errors)
    for tag in ph:
        with np.load(pkt/(tag+'.npz')) as f:
            e=[r for r in errors if r['tag']==tag]
            assert len(e)==len(f['d']) and sum(int(r['total']) for r in e)==f['d'].size
            assert sum(int(r['nz']) for r in e)==np.count_nonzero(f['d'])
    summary=dict(checks=sum(map(len,ph.values())),phase_checks={k:len(v) for k,v in ph.items()},
        steps_each_way=N*len(errors),bodies=len(ref['bodies']),baths=len(ref['baths']),maps=maps,
        dynamics_nz=sum(int(r['nz']) for r in errors),dynamics_total=sum(int(r['total']) for r in errors),
        kick_nz=sum(r['nz'] for r in ref['kick'].values()),
        kick_total=sum(r['total'] for r in ref['kick'].values()),
        shift_nz=sum(r['shift_nz']for r in maps),shift_total=sum(r['shift_total']for r in maps),
        worst_x=max(float(r['max_x']) for r in errors),worst_v=max(float(r['max_v'])for r in errors),
        stop_time_or_end={k:{'elapsed':float(r['elapsed']),'rms_x':float(r['rms_x'])} for k,r in last.items()},
        packet_bytes=sum(f.stat().st_size for f in pkt.glob('*') if f.is_file()))
    dump(dest/'summary.json',summary)
    print(json.dumps(summary,indent=2),flush=True)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('root',choices=['0p','0m'])
    a.add_argument('mode',choices=['all','encode','decode','check'],nargs='?',default='all')
    a.add_argument('--wait',type=int,default=0,help='seconds to wait for each new file')
    a.add_argument('--depth',type=int,default=3)
    a.add_argument('--out',type=Path)
    p=a.parse_args()
    dest=p.out or BASE/'reverse'/p.root
    if p.mode in ('all','encode'):encode(dest,p.root,p.depth,p.wait)
    if p.mode in ('all','decode'):dump(dest/'decoded.json',decode(dest/'packet'))
    if p.mode in ('all','check'):check(dest)

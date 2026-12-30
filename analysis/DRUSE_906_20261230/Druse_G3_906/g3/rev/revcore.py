"""Trajectory-specific LAMMPS roundtrip. Binary64, same Hamiltonian, no fixed-point surrogate.

The packet contains a full final state and small signed integer corrections at each
block. These are additional information. Exact decoder agreement verifies a numerical
inverse with side information; it is not a physical claim of spontaneous reversal.
"""
from pathlib import Path
import sys
import hashlib
import csv
import json
import time
import numpy as np

# If packaged separately, the caller may provide engine.py on PYTHONPATH.
here=Path(__file__).resolve().parent
for root in (here.parent/'code',here.parent/'base',here.parent.parent/'du'/'code'):
    if (root/'engine.py').exists():sys.path.insert(0,str(root));break
from engine import MD

def digest(x,v):
    h=hashlib.sha256()
    for y in (x,v):h.update(np.ascontiguousarray(y,dtype='<f8').tobytes())
    return h.hexdigest()

def residual(target,predicted):
    """Store the difference in binary64 encodings, usually a few ulps."""
    assert np.isfinite(target).all() and np.isfinite(predicted).all()
    assert np.max(np.abs(target-predicted))<1.e-8
    assert np.array_equal(np.signbit(target),np.signbit(predicted))
    d=target.view(np.int64)-predicted.view(np.int64)
    return d

def pack(a):
    a=np.asarray(a)
    for k in (np.int8,np.int16,np.int32,np.int64):
        if np.max(np.abs(a))<=np.iinfo(k).max:return a.astype(k)
    raise ValueError('integer overflow')

def correct(predicted,d):
    return (predicted.view(np.int64)+d.astype(np.int64)).view(np.float64)

def undo_heat(v,r):
    if r==1.:return v
    m=v.mean(0)
    return m+(v-m)/r

def invert_block(x,v,dt,steps,r):
    m=MD(x,-undo_heat(v,r),dt)
    m.run(steps)
    z=(m.get('x'),-m.get('v'))
    m.close()
    return z

def rms(x):
    return float(np.sqrt(np.mean((x*x).sum(axis=1))))

def encode(name,folder,initial,dt,steps,fac,checkpoints=None):
    """Rerun one forward stage, generate low-bit correction records and reference hashes."""
    x,v=initial
    steps=np.broadcast_to(steps,(len(fac),)).astype(int)
    assert min(steps)>0
    start=time.time()
    m=MD(x,v,dt)
    refs=[digest(x,v)]
    residuals=[]
    errors=[]
    states=[(x,v)]  # Transient references used only for error diagnostics.
    for j,(n,r) in enumerate(zip(steps,fac)):
        m.run(int(n))
        q=m.get('x');p=m.get('v')
        if r!=1.:
            c=p.mean(0);p=c+(p-c)*r;m.set('v',p)
        a,b=invert_block(q,p,dt,int(n),r)
        dd=np.stack([residual(x,a),residual(v,b)])
        errors.append(dict(stage=name,j=j+1,rms_x=rms(a-x),rms_v=rms(b-v),
                           max_x=float(np.max(np.abs(a-x))),max_v=float(np.max(np.abs(b-v))),
                           nonzero=int(np.count_nonzero(dd)),total=dd.size))
        residuals.append(dd)
        x,v=q,p
        refs.append(digest(x,v))
        states.append((x,v))
        if checkpoints and j+1 in checkpoints:
            assert refs[-1]==checkpoints[j+1],(name,j+1,refs[-1],checkpoints[j+1])
        if (j+1)%50==0:print('forward',name,j+1,round(time.time()-start,2),flush=True)
    m.close()
    assert not checkpoints or all(refs[j]==h for j,h in checkpoints.items())
    rr=pack(residuals)
    np.savez_compressed(folder/(name+'.npz'),dt=dt,steps=steps,fac=fac,delta=rr)
    np.save(folder/(name+'_fwd.npy'),refs)
    print('encoded',name,len(fac),'max x and v',max(q['max_x']for q in errors),max(q['max_v']for q in errors),'elapsed',round(time.time()-start,2),flush=True)
    return states,errors

def decode(name,folder,final):
    """No reference state or hash is read. Every step calls LAMMPS."""
    with np.load(folder/(name+'.npz')) as f:
        dt=float(f['dt']);steps=f['steps'];fac=f['fac'];cor=f['delta']
    x,v=final
    hashes=[digest(x,v)]
    start=time.time()
    for j in reversed(range(len(fac))):
        a,b=invert_block(x,v,dt,int(steps[j]),fac[j])
        x,v=correct(a,cor[j,0]),correct(b,cor[j,1])
        hashes.append(digest(x,v))
        if j%50==0:print('inverse',name,j,round(time.time()-start,2),flush=True)
    return (x,v),hashes

def float_control(name,states,dt,steps,fac,mode='undo_heat',limit=1.0):
    """Reset-free LAMMPS, no correction, no stored state re-injected."""
    x,v=states[-1]
    steps=np.broadcast_to(steps,(len(fac),)).astype(int)
    m=MD(x,-v,dt)
    out=[];back=0
    for j in reversed(range(len(fac))):
        if mode=='undo_heat' and fac[j]!=1.:
            m.set('v',undo_heat(m.get('v'),fac[j]))
        m.run(int(steps[j]));back+=int(steps[j])
        x,v=m.get('x'),-m.get('v')
        ex,ev=states[j]
        out.append(dict(stage=name,control=mode,back_steps=back,t_back=round(back*dt,10),
                        rms_x=rms(x-ex),rms_v=rms(v-ev),max_x=float(np.abs(x-ex).max())))
        if out[-1]['rms_x']>limit:break
    m.close()
    print('control',out[-1],flush=True)
    return out

def save_csv(path,rows):
    with path.open('w')as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)

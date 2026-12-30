"""Encoder, independent packet decoder and hash checks. Run from rev/."""
from revcore import *
import argparse

def archived(f):
    return {int(j):digest(x,v)for j,x,v in zip(f['j'],f['x'],f['v'])}

def impulse(x,u,off,amp):
    a=(x-x.mean(0))@u
    h=amp*np.tanh((a-off)[:,None]/.65)*u
    return h-h.mean(0)

def encode_case(tag,dest,key=0):
    root=here.parent
    p=np.load(root/'data'/(tag.split('-')[0]+'.npz'))
    z=np.load(root/'cases'/(tag+'-ids.npz'))
    b=np.load(root/'cases'/(tag+'.npz'))
    initial=(p['x'],p['v']);ix=z['ix'];notix=np.ones(len(p['x']),bool);notix[ix]=False
    assert not np.any(p['born'][ix]==0)
    dv=impulse(p['x'],z['u'],float(z['off']),float(z['amp']))
    assert np.array_equal(dv,z['dv'])
    start=(p['x'],p['v']*z['sign']+dv)
    residual_v=pack(residual(p['v'],(start[1]-dv)*z['sign']))
    dt=float(b['dt']);steps=round(.24/dt);fac=b['thermo'][:,1]
    states,errors=encode('fracture',dest,start,dt,steps,fac,archived(b))
    controls=float_control('fracture',states,dt,steps,fac,'negate_only')
    x,v=states[-1]
    q=x[ix];w=v[ix];cq=q.mean(0);cw=w.mean(0)
    dq=pack(residual(q,(q-cq)+cq));dw=pack(residual(w,(w-cw)+cw))
    np.savez_compressed(dest/'partition.npz',ix=ix,restx=x[notix],restv=v[notix],
                       cx=cq,cv=cw,dq=dq,dw=dw,u=z['u'],off=z['off'],amp=z['amp'],
                       sign=z['sign'],subtract_kick=residual_v)
    print('partition',len(ix),sum(notix),flush=True)
    f=root/'growth'/(tag+f'_{key}.npz')
    for _ in range(180):
        if f.exists():
            try:
                g=np.load(f);test=g['x'][-1];break
            except Exception:pass
        time.sleep(1)
    else:raise RuntimeError('missing '+str(f))
    nf=int(g['old'])
    assert nf==len(ix)
    x0,v0=g['x'][0],g['v'][0]
    assert digest(q-cq,w-cw)==digest(x0[:nf],v0[:nf])
    dt=float(g['dt']);steps=round(.24/dt);fac=g['thermo'][:,1]
    states,ee=encode('growth',dest,(x0,v0),dt,steps,fac,archived(g))
    errors.extend(ee)
    np.savez_compressed(dest/'final.npz',x=states[-1][0],v=states[-1][1])
    save_csv(dest/'errors.csv',errors)
    out=dict(tag=tag,key=key,g2_atoms=len(p['x']),fragment=len(ix),n_bath=len(x0)-nf,
             archived_fracture=len(archived(b)),archived_growth=len(archived(g)),
             g2=digest(*initial),bath=digest(x0[nf:],v0[nf:]),
             max_single_block_x=max(r['max_x']for r in errors),
             max_single_block_v=max(r['max_v']for r in errors),
             nonzero=sum(r['nonzero']for r in errors),components=sum(r['total']for r in errors))
    (dest/'references.json').write_text(json.dumps(out,indent=2))
    for mode in ('negate_only','undo_heat'):
        controls.extend(float_control('growth',states,dt,steps,fac,mode))
    save_csv(dest/'controls.csv',controls)

def decode_case(dest):
    # Only four files are opened here. Neither forward reference frames nor
    # forward hashes are accessible from decode() or decode_case().
    z=np.load(dest/'final.npz')
    (q,w),hg=decode('growth',dest,(z['x'],z['v']))
    meta=np.load(dest/'partition.npz');ix=meta['ix']
    bath=digest(q[len(ix):],w[len(ix):])
    N=len(ix)+len(meta['restx'])
    x=np.empty((N,3));v=np.empty_like(x)
    x[ix]=correct(q[:len(ix)]+meta['cx'],meta['dq'])
    v[ix]=correct(w[:len(ix)]+meta['cv'],meta['dw'])
    rest=np.ones(N,bool);rest[ix]=False
    x[rest]=meta['restx'];v[rest]=meta['restv']
    (a,b),hf=decode('fracture',dest,(x,v))
    dv=impulse(a,meta['u'],float(meta['off']),float(meta['amp']))
    b=correct((b-dv)*meta['sign'],meta['subtract_kick'])
    h=digest(a,b)
    np.save(dest/'fracture_back.npy',hf);np.save(dest/'growth_back.npy',hg)
    (dest/'decoded.json').write_text(json.dumps(dict(g2=h,bath=bath),indent=2))
    print('G2 recovered',h,flush=True)

def check_case(dest):
    ref=json.loads((dest/'references.json').read_text())
    result=json.loads((dest/'decoded.json').read_text())
    for key in ('g2','bath'):assert ref[key]==result[key],key
    data={}
    for name in ('fracture','growth'):
        fwd=np.load(dest/(name+'_fwd.npy'));inv=np.load(dest/(name+'_back.npy'))
        assert np.array_equal(fwd,inv[::-1])
        q=np.load(dest/(name+'.npz'))
        data[name]=dict(checks=len(fwd),steps=int(q['steps'].sum()),max_ulp=int(abs(q['delta']).max()))
    rows=list(csv.DictReader((dest/'controls.csv').open()))
    for r in rows:data['last_'+r['stage']+'_'+r['control']]=r
    data['packet_bytes']={f:(dest/(f+'.npz')).stat().st_size for f in ('final','growth','partition','fracture')}
    data['total_packet_bytes']=sum(data['packet_bytes'].values())
    summary={**ref,**data}
    (dest/'summary.json').write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2),flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('task',choices=['encode','decode','check','all'])
    parser.add_argument('--tag',default='raw-042-010-p')
    parser.add_argument('--key',default=0,type=int)
    parser.add_argument('--folder',type=Path,default=here/'packet')
    args=parser.parse_args()
    args.folder.mkdir(exist_ok=True,parents=True)
    if args.task in ('all','encode'):encode_case(args.tag,args.folder,args.key)
    if args.task in ('all','decode'):decode_case(args.folder)
    if args.task in ('all','check'):check_case(args.folder)

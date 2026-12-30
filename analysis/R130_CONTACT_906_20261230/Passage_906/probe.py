"""Reproduce both branches without replay. Instrument the original calls before and after linked()."""
import os,sys,csv,tempfile,itertools,concurrent.futures,multiprocessing
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'source/traces/loop'))
import loop as old
from sim import init,MD,wrap,L,origin,other,N
from dense import parse,step
rc=2.3
indices=np.triu_indices(N,1)
inc=np.isin(indices[0],[origin,other]) | np.isin(indices[1],[origin,other])
sel=(indices[0]==origin)&(indices[1]==other)
assert sel.sum()==1 and inc.sum()==509 and len(sel)==32640
def table(f):
    with (HERE/f).open() as h:return list(csv.DictReader(h))
def write(f,a):
    with (HERE/f).open('w')as h:
        w=csv.DictWriter(h,fieldnames=a[0],lineterminator='\n')
        w.writeheader();w.writerows(a)
def distances(x):
    delta=wrap(x[indices[0]]-x[indices[1]])
    return np.sqrt(np.einsum('ij,ij->i',delta,delta))
def transition(a,b):
    return (a>=rc)&(b<rc),(a<rc)&(b>=rc)
def local(x,v0,v1,F,s,h):
    # One exact adjacent velocity-Verlet position on either side. No changes to the MD state.
    a=distances(x-s*h*v0+.5*h*h*F)
    b=distances(x)
    c=distances(x+s*h*v1+.5*h*h*F)
    i,j=transition(a,b);u,w=transition(b,c)
    res={'prev_r':a[sel][0],'r':b[sel][0],'next_r':c[sel][0]}
    for label,mask in [('pair',sel),('end',inc),('any',slice(None))]:
        res.update({label+'_gap':np.min(np.abs(b[mask]-rc)),
                    label+'_in':int(i[mask].sum()+u[mask].sum()),
                    label+'_out':int(j[mask].sum()+w[mask].sum())})
    return res
def micro(md,path,s,x,v):
    md.reset(x%L,s*v)
    md.l.command(f'dump tr tracked custom 1 {path} id x y z vx vy vz')
    md.l.command('dump_modify tr sort id format float %.17g')
    md.run(.125)
    md.l.command('undump tr')
    lines=path.read_text().splitlines()
    assert len(lines)==11*(1+round(.125/md.dt))
    rows=np.fromstring(' '.join(' '.join(lines[a+9:a+11])for a in range(0,len(lines),11)),sep=' ').reshape(-1,2,7)
    assert np.all(rows[:,:,0]==[origin+1,other+1])
    dif=rows[:,0,1:]-rows[:,1,1:]
    q=wrap(dif[:,:3]);r=np.linalg.norm(q,axis=1)
    dr=np.sum(q*dif[:,3:],axis=1)/r
    out=md.field('x')%L
    assert np.max(abs(wrap(rows[0,:,1:4]-x[[origin,other]])))<1e-12
    assert np.max(abs(wrap(rows[-1,:,1:4]-out[[origin,other]])))<1e-12
    return out,s*md.field('v'),np.stack([r,dr],axis=1)
def one(args):
    n,seed,s,j,word,detail=args
    x,v=init(seed,1,1)
    z=[(m,None if a is None else (a-j)%3,b) for m,a,b in parse(word)]
    md=MD(1/n);md.reset(x,s*v)
    md.l.command(f'group tracked id {origin+1} {other+1}')
    rows=[];trace=[];snap=[]
    with tempfile.TemporaryDirectory() as folder:
        for k in range(1,17):
            if s==1:
                z=step(z,s)[1]
                if detail:x,v,data=micro(md,Path(folder)/'d.txt',s,x,v)
                else:x,v,_=old.free(md,x,v,s)
            before=v.copy()
            forces=md.field('f')
            z,v,r=old.linked(z,x,v,s,True,True)
            details=local(x,before,v,forces,s,1/n)
            if detail:snap.append(np.stack([x.copy(),before,v.copy(),forces]))
            b=dict(rate=n,seed=seed,sign=s,port=j,start=word,k=k,t=s*(k-(s<0))/8,
                   active=r[0],B=r[1],W=r[2],R=r[3],test=r[4])
            b.update(details)
            e=wrap(x[origin]-x[other])/b['r']
            b['lab_before']=float(e@(before[origin]-before[other]))
            b['in_path']=s*b['lab_before']
            b['out_path']=s*float(e@(v[origin]-v[other]))
            assert abs(b['r']-r[5])<1e-12
            if r[0]:
                assert abs(r[4]+b['in_path'])<1e-10 and abs(r[4]-b['out_path'])<1e-10
            if s==-1:
                z=step(z,s)[1]
                if detail:x,v,data=micro(md,Path(folder)/'d.txt',s,x,v)
                else:x,v,_=old.free(md,x,v,s)
            b.update(ring=old.text(z),length=len(z))
            rows.append(b)
            if detail:trace.append(data)
    md.close()
    if detail:
        a=np.stack(trace)
        path=np.concatenate([u[:-1,0]for u in a]+[a[-1,-1:,0]])
        for i,b in enumerate(rows):
            off=(i+(s==1))*(n//8)
            assert abs(path[off]-b['r'])<1e-11
            if off>0:assert abs(path[off-1]-b['prev_r'])<1e-10
            if off<len(path)-1:assert abs(path[off+1]-b['next_r'])<1e-10
        tag=f'{seed}_{s}_{word}_{n}'
        np.savez_compressed(HERE/'detail'/f'{tag}.npz',micro=a,at_gate=np.stack(snap))
    return rows
def main():
    assert transition(np.array([2.31,1.,2.,3.]),np.array([2.2,1.,2.4,3.]))[0].tolist()==[True,False,False,False]
    assert transition(np.array([2.31,1.,2.,3.]),np.array([2.2,1.,2.4,3.]))[1].tolist()==[False,False,True,False]
    (HERE/'detail').mkdir(exist_ok=True)
    oldrows=[q for q in table('source/history/transfer.csv') if q['rate']=='2048']
    tasks=[]
    for q in oldrows:
        seed,s,j=int(q['seed']),int(q['sign']),int(q['port'])
        detailed=bool(int(q['first_R'])) or (seed==90816 and q['w']=='539A0')
        for word in (q['w'],q['u']):
            for n in ([2048,1024,4096] if detailed else [2048]):
                tasks.append((n,seed,s,j,word,detailed))
    tasks.sort(key=lambda x:(x[1]!=90816,not x[-1],x[2],x[1]))
    assert len(tasks)==len(set(tasks))==148
    out=[]
    with concurrent.futures.ProcessPoolExecutor(max_workers=int(os.environ.get('JOBS','6')),mp_context=multiprocessing.get_context('spawn'))as ex:
        for i,path in enumerate(ex.map(one,tasks),1):
            out.extend(path)
            if i==6 or i%30==0 or i==len(tasks):
                write('gates.csv',out);print(i,len(out),flush=True)
    assert len(out)==2368
if __name__=='__main__':main()

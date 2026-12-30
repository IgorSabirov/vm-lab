"""One-shot matched direction controls for the archived Trace experiment."""
import csv, hashlib, itertools, multiprocessing, os, sys, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE=Path(__file__).resolve().parent
BASE=HERE.parent/'traces'
sys.path.insert(0,str(BASE))
SEEDS=range(90731,90747)
SIGNS=(1,-1)
RATES=(1024,2048)

def save(name,rows):
    with (HERE/name).open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def evaluate(key):
    import numpy as np
    import intervene as old
    old.guard()
    rate,seed,s=key
    norm=np.linalg.norm
    i,j=old.origin,old.other
    assert (i,j)==(168,171)
    rng=np.random.Generator(np.random.PCG64([31415926,seed,s+1]))
    angles=rng.uniform(0,2*np.pi,6)
    md=old.MD(1/rate)
    try:
        z=old.dense.parse('014528A')
        x,v=old.init(seed,1,1)
        prefix=[]
        for k in range(1,17):
            if s>0:z,x,v=old.free(md,z,x,v,s)
            before=v.copy()
            z,v,r=old.L.linked(z,x,v,s,1,1)
            if r[0]:
                fork=k
                break
            if s<0:z,x,v=old.free(md,z,x,v,s)
            prefix.append(old.obs(z,r))
        else:
            raise AssertionError('No permitted contact in archived geometry')
        assert set(np.flatnonzero(np.any(before!=v,axis=1)))=={i,j}
        centre=(v[i]+v[j])/2
        axis=v[i]-v[j]
        erase=before[i]-before[j]
        radius=norm(axis)
        assert radius>0
        e=axis/radius
        longitudinal=e*np.dot(e,erase)
        u=erase-longitudinal
        w=np.cross(e,u)
        chord=norm(axis-erase)
        shift=norm(before-v)
        assert abs(chord-np.sqrt(2)*shift)<1e-12
        sides=[('keep',None,None,v),('erase',None,0.,before)]
        for a,theta in enumerate(angles,1):
            pair=[]
            for b in (0,1):
                angle=(theta+np.pi*b)%(2*np.pi)
                rel=longitudinal+np.cos(angle)*u+np.sin(angle)*w
                var=v.copy()
                var[i]=centre+rel/2
                var[j]=centre-rel/2
                sides.append(('cone',2*a-1+b,angle,var))
                pair.append(rel)
            assert norm(pair[0]+pair[1]-2*longitudinal)<1e-12
        rows=[]
        baseline={}
        for mode,index,theta,velocity in sides:
            rel=velocity[i]-velocity[j]
            errors=dict(dp=norm((velocity[i]+velocity[j])-2*centre),
                        dK=abs(np.sum(velocity[[i,j]]**2)-np.sum(v[[i,j]]**2))/2,
                        d_speed=abs(norm(rel)-radius),
                        d_chord=abs(norm(rel-axis)-(0 if mode=='keep' else chord)),
                        d_norm=abs(norm(velocity-v)-(0 if mode=='keep' else shift)))
            assert max(errors.values())<1e-11
            zz,xx,vv=z.copy(),x.copy(),velocity.copy()
            seq=prefix.copy()
            # The common R has finished. Finish the negative tick, if necessary.
            if s<0:zz,xx,vv=old.free(md,zz,xx,vv,s)
            seq.append(old.obs(zz,r))
            for step in range(fork+1,17):
                zz,xx,vv,q=old.L.tick(md,zz,xx,vv,s,1,1)
                seq.append([q[0],q[1],q[4],q[7],q[8]])
            assert len(seq)==16
            if mode!='cone':baseline[mode]=seq
            first_word=old.first(baseline['keep'],seq,0)
            first_length=old.first(baseline['keep'],seq,1)
            assert first_word==old.first(baseline['keep'],seq,3)
            if first_word:assert first_word>fork
            if first_length:assert first_word and first_length-first_word>=(2 if s>0 else 0)
            def joined(col,sep='|'):
                return sep.join(str(t[col]) for t in seq)
            rows.append(dict(rate=rate,seed=seed,sign=s,fork=fork,mode=mode,azimuth_id=index,
                        theta=theta,cone_radius=norm(u),relative_speed=radius,
                        chord=chord,velocity_shift=shift,**errors,
                        first_word=first_word,first_length=first_length,
                        min_abs_test=min(abs(t[4]) for t in seq if t[2]),
                        active=joined(2,''),swap=joined(3,''),words=joined(0),lengths=joined(1)))
    finally:
        md.close()
    return rows,baseline

def check_records(rows,baseline):
    first=rows[0]
    folder=BASE/'trials'/str(first['rate'])
    seed=first['seed']
    with (folder/f'{seed}.csv').open() as f:
        stat,=[r for r in csv.DictReader(f) if int(r['sign'])==first['sign']]
    for k in ('fork','first_word','first_length'):
        assert (stat[k] or '')==str(rows[1][k] or '')
    with (folder/f'paths_{seed}.csv').open() as f:
        ref=[r for r in csv.DictReader(f) if int(r['sign'])==first['sign'] and r['future_read']=='1']
    assert len(ref)==32
    errors=[]
    for r in ref:
        actual=baseline['keep' if r['keep']=='1' else 'erase'][int(r['k'])-1]
        assert actual[:4]==[r['word'],int(r['length']),int(r['active']),int(r['swap'])]
        errors.append(abs(actual[4]-float(r['radial_test'])))
    assert max(errors)<1e-10
    return dict(rate=first['rate'],seed=seed,sign=first['sign'],fork=first['fork'],
                matched_ticks=len(ref),max_test_error=max(errors))

def main():
    assert __debug__
    assert hashlib.sha256((HERE/'PLAN.md').read_bytes()).hexdigest()=='439a6acb562b55c31ef8799ce321bd2cd31be178f25a836ef3810c91bd72dc06'
    assert hashlib.sha256((BASE/'intervene.py').read_bytes()).hexdigest()=='5fc2671454198d004d6b1d0ebfef752fd1dc1f8b8729512c0e80f3178c302ac8'
    for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS','MKL_NUM_THREADS']:
        os.environ[k]='1'
    start=time.monotonic()
    tasks=list(itertools.product(RATES,SEEDS,SIGNS))
    result=[]
    with ProcessPoolExecutor(max_workers=5,mp_context=multiprocessing.get_context('spawn')) as pool:
        for i,block in enumerate(pool.map(evaluate,tasks),1):
            result.append(block)
            if i%4==0:
                print(f'{i}/{len(tasks)} in {time.monotonic()-start:.1f} s',flush=True)
    matches=[check_records(*t) for t in result]
    rows=[r for rr,base in result for r in rr]
    assert len(rows)==2*32*14
    save('paths.csv',rows)
    save('archive.csv',matches)
    print('Archive matched',sum(r['matched_ticks'] for r in matches),'ticks',flush=True)

if __name__=='__main__':main()

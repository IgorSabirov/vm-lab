"""Replay the three word-only pairs from t=0 with the unchanged Trace_906 operations."""
import csv,sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'traces'))
import intervene as T
from sim import wrap
N=64

def selected(rate):
    selected=[]
    for seed in range(90731,90747):
        with (T.ROOT/'trials'/str(rate)/f'{seed}.csv').open() as f:
            for r in csv.DictReader(f):
                if r['first_word'] and not r['first_length']:
                    selected.append((seed,int(r['sign']),int(r['fork'])))
    return selected

def experiment(md,seed,s,fork,rate):
    x0,v0=T.init(seed,1,1)
    md.reset(x0,v0)
    E0=md.l.get_thermo('etotal')
    runs={}
    def sample(u,x,v,r):
        w,ell,active,swap,radial=r
        et=md.l.get_thermo('etotal')
        return ([w,ell,active,swap,radial,abs((et-E0)/E0),np.linalg.norm(v.sum(axis=0))],x.copy(),v.copy())
    z=T.dense.parse('014528A')
    x,v=x0.copy(),v0.copy()
    prefix=[]
    for k in range(1,fork+1):
        if s>0:z,x,v=T.free(md,z,x,v,s)
        old=v.copy()
        z,v,r=T.L.linked(z,x,v,s,1,1)
        assert bool(r[0])==(k==fork)
        if k==fork:break
        if s<0:z,x,v=T.free(md,z,x,v,s)
        prefix.append(sample(z,x,v,T.obs(z,r)))
    assert set(np.flatnonzero(np.any(v!=old,axis=1)))=={T.origin,T.other}
    assert np.max(abs(v.sum(0)-old.sum(0)))<1e-10 and abs(np.sum(v*v)-np.sum(old*old))<1e-10
    # Save the energy of this fork: in the positive direction no integration
    # occurs between the shared event and the first sample of either arm.
    E_fork=md.l.get_thermo('etotal')
    for read in (1,0):
        for keep in (1,0):
            u,a,b=z.copy(),x.copy(),v.copy()
            if not keep:b[[T.origin,T.other]]=old[[T.origin,T.other]]
            assert keep or np.array_equal(b,old)
            if s<0:u,a,b=T.free(md,u,a,b,s)
            p=sample(u,a,b,T.obs(u,r))
            if s>0:p[0][5]=abs((E_fork-E0)/E0)
            trace=prefix+[p]
            for k in range(fork+1,N+1):
                u,a,b,q=T.L.tick(md,u,a,b,s,1,read)
                trace.append(sample(u,a,b,[q[0],q[1],q[4],q[7],q[8]]))
            runs[read,keep]=trace
    # Uninterrupted tick on the keep arm, as in the original experiment.
    u,a,b=T.dense.parse('014528A'),x0.copy(),v0.copy()
    for k in range(N):
        u,a,b,q=T.L.tick(md,u,a,b,s,1,1)
        r,ux,vx=runs[1,1][k]
        assert r[:5]==[q[0],q[1],q[4],q[7],q[8]]
        assert np.array_equal(a,ux) and np.array_equal(b,vx)
        assert runs[0,0][k][0][:4]==runs[0,1][k][0][:4]
    with (T.ROOT/'trials'/str(rate)/f'paths_{seed}.csv').open() as f:
        count=0
        for row in csv.DictReader(f):
            if int(row['sign'])!=s:continue
            j,arm,k=map(int,(row['future_read'],row['keep'],row['k']))
            new=runs[j,arm][k-1][0]
            assert new[:4]==[row['word'],int(row['length']),int(row['active']),int(row['swap'])]
            assert abs(new[4]-float(row['radial_test']))<1e-8
            count+=1
        assert count==64
    return runs

def main(out):
    T.guard()
    picks=selected(1024)
    assert picks==selected(2048)==[(90734,1,2),(90738,-1,4),(90745,1,2)]
    out.mkdir(exist_ok=True,parents=True)
    baseline={}
    drift=[]
    rows=[]
    for rate in (1024,2048):
        md=T.MD(1/rate)
        for seed,s,fork in picks:
            runs=experiment(md,seed,s,fork,rate)
            for (read,keep),trace in runs.items():
                for k,(r,x,v) in enumerate(trace,1):
                    key=(seed,s,read,keep,k)
                    rows.append([rate,*key,*r])
                    if rate==1024:
                        baseline[key]=(r,x,v)
                    else:
                        q,x0,v0=baseline[key]
                        dx=wrap(x-x0)
                        dv=v-v0
                        rms=lambda a:float(np.sqrt(np.mean(np.sum(a*a,axis=1))))
                        drift.append([*key,int(q[0]!=r[0]),int(q[1]!=r[1]),int(q[2]!=r[2]),int(q[3]!=r[3]),
                                      abs(q[4]-r[4]),rms(dx),rms(dv),np.max(abs(dx)),np.max(abs(dv))])
            print('Matched original prefix, direct tick and no-read control',seed,s,rate,flush=True)
        md.close()
    T.save(out/'extended.csv','rate seed sign future_read keep k word length active swap radial_test rel_energy_error momentum',rows)
    T.save(out/'drift.csv','seed sign future_read keep k word_diff length_diff active_diff swap_diff delta_radial_test rms_x rms_v max_x max_v',drift)
if __name__=='__main__':main(Path(sys.argv[1]))

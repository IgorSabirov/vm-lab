import ctypes as ct
from pathlib import Path
import numpy as np
from model import DATA, make_lattice, mechanical

def run(n, variant, seed, step, duration=1600.):
    h,xyz,keep=make_lattice(n,variant)
    K=mechanical(h)
    rng=np.random.default_rng(seed)
    size=6*n*n
    ik=np.r_[keep,keep+3*n*n]
    q=rng.uniform(-.24,.24,size)[ik]
    v=rng.uniform(-.9,.9,size)[ik]
    s=rng.choice([-1,1],size).astype('i')[ik]
    shape=np.tile(np.where(xyz[:,2]==0,0.,.1),2)
    dof=len(s)
    cap=240
    ticks=np.empty((dof,cap))
    counts=np.zeros(dof,'i')
    d=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
    i=np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS')
    solve=ct.CDLL(str(Path(__file__).with_name('active.so'))).run
    solve.argtypes=[ct.c_int,ct.c_int,ct.c_double,ct.c_double,ct.c_double,i,i,d,d,d,d,i,d,i,ct.c_int]
    result=solve(dof,round(duration/step),step,duration-520.,.08/size,K.indptr,K.indices,K.data,shape,q,v,s,ticks,counts,cap)
    if result or counts.min()<90: raise RuntimeError((result,counts.min(),counts.max()))
    events=[arr[:cnt] for arr,cnt in zip(ticks,counts)]
    prefix='active' if duration==1600. else f'long{duration:g}'
    np.savez_compressed(DATA/f'{prefix}_{variant}_{seed}_{step:g}.npz',counts=counts,ticks=np.concatenate(events),keep=ik)
    return counts.min(), counts.max()

if __name__=='__main__':
    from concurrent.futures import ThreadPoolExecutor
    from itertools import product
    control=[(13,v,s,.02) for v,s in product(('clean','bare','full'),(5000,5001,5002))]
    fine=[(13,v,5000,.01) for v in ('clean','bare','full')]
    with ThreadPoolExecutor(4) as pool:
        jobs=[(args,pool.submit(run,*args)) for args in control+fine]
        for args,j in jobs: print(args,j.result(),flush=True)
        long=[(13,v,s,.02,6400.) for v,s in product(('clean','full'),(5000,5001,5002))]
        long.extend((13,v,5000,.01,6400.) for v in ('clean','full'))
        jobs=[(args,pool.submit(run,*args)) for args in long]
        for args,j in jobs: print(args,j.result(),flush=True)

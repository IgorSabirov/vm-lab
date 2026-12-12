from pathlib import Path
import numpy as np
import ctypes as c
import sys,time,hashlib
BASE=Path(__file__).resolve().parents[1]
def simulate(x,delta,h,n,action):
    mat=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
    dll=c.CDLL(str(BASE/'step.so'))
    dll.batch.argtypes=[c.c_int,mat,c.c_double,c.c_double,c.c_int,c.c_int,c.c_int,mat,mat]
    cap=n*2+8
    times=np.full((len(x),7,cap),np.nan)
    v=np.empty((len(x),n))
    assert dll.batch(len(x),x,delta,h,n,action,cap,times,v)==0
    assert np.isfinite(v).all() and (v>0).all() and (np.diff(times[:,0,:n])>0).all()
    return times,v
def prep(family,split):
    idx=['fit','select','test','transfer'].index(split)
    seed=12001+idx+100*['A','near','wide'].index(family)
    rg=np.random.default_rng(seed)
    if family=='A':
        n=[512,192,256,128][idx]
        x=rg.uniform([7,9,9,9,7,7,7],[9,17,17,17,9,9,9],size=(n,7))
    else:
        n=[128,64,96][idx]
        x=np.full((n,7),7.8)
        if family=='near':
            s=np.repeat([15.615828,15.69131],n//2)+rg.uniform(-.00003,.00003,n)
        else:
            s=rg.uniform(15.60,15.71,n)
        x[:,1:4]=s[:,None]
    return x
def go(family,split,h):
    tic=time.monotonic()
    x=prep(family,split)
    delta=-.006 if split=='transfer' else .006
    if family=='A' and h!=.00025:x=x[:32]
    n=25 if family=='A' else 7
    actions=[0] if family=='A' else range(6)
    T,V=zip(*(simulate(x,delta,h,n,a) for a in actions))
    path=BASE/'data'/f'{family}_{split}_{h*1e6:g}.npz'
    np.savez_compressed(path,x=x,delta=delta,h=h,events=np.array(T),v=np.array(V))
    print(path.name,len(x),'rows',round(time.monotonic()-tic,2),'s',flush=True)
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='train':
        for split in ['fit','select']:
            for f in ['A','near','wide']:go(f,split,.00025)
    elif mode=='test':
        for line in (BASE/'freeze/locked.sha256').read_text().splitlines():
            digest,f=line.split()
            assert hashlib.sha256((BASE/f).read_bytes()).hexdigest()==digest,f
        for h in [.00025,.0005,.000125]:
            for f in ['A','near','wide']:go(f,'test',h)
        go('A','transfer',.00025)
    else: raise ValueError(mode)

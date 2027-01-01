from scipy.integrate._ivp.rk import DOP853
import numpy as np
from simulate import BASE,prep
import ctypes as c
import time,sys,hashlib
import learner
from pathlib import Path
import json
folder=BASE/'refined'
(folder/'data').mkdir(exist_ok=True,parents=True)
(folder/'freeze').mkdir(exist_ok=True)
def accurate(x,delta,n,action,strict=False):
    coeff=np.concatenate([DOP853.A.ravel(),DOP853.B,DOP853.E5[:12],DOP853.E3[:12]])
    assert DOP853.E5[12]==DOP853.E3[12]==0
    dll=c.CDLL(str(BASE/'adaptive.so'))
    mat=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
    dll.adaptive.argtypes=[c.c_int,mat,c.c_double,c.c_double,c.c_double,c.c_int,c.c_int,c.c_int,mat,mat,mat]
    cap=n*2+8;T=np.full((len(x),7,cap),np.nan);V=np.zeros((len(x),n))
    tol,hmax=(1.e-13,.0008) if strict else (2.e-12,.003)
    assert dll.adaptive(len(x),x,delta,tol,hmax,n,action,cap,T,V,coeff)==0
    assert (V>0).all() and (np.diff(T[:,0,:n])>0).all()
    return T,V
def new_inputs(f,s):
    j=['fit','select','test'].index(s)
    n=[128,64,96][j]
    rg=np.random.default_rng((13101 if f=='near' else 13201)+j)
    x=np.full((n,7),7.8)
    a=np.repeat([15.615828,15.69131],n//2)+rg.uniform(-.00003,.00003,n) if f=='near' else rg.uniform(15.6,15.71,n)
    x[:,1:4]=a[:,None]
    return x
def go(f,s,fresh=False,strict=False):
    x=new_inputs(f,s) if fresh else prep(f,s)
    d=-.006 if s=='transfer' else .006
    n=25 if f=='A' else 7
    tick=time.monotonic()
    if strict:x=np.ascontiguousarray(x[::8])
    T,V=zip(*(accurate(x,d,n,a,strict) for a in range(1 if f=='A' else 6)))
    prefix='' if fresh else 'old_'
    # Suffix 250 in refined/ is only an interface for the unchanged reader, not a step.
    path=folder/'data'/f"{prefix}{f}_{s}_{1 if strict else 250}.npz"
    np.savez_compressed(path,x=x,delta=d,events=np.array(T),v=np.array(V),solver='DOP853',rtol=1.e-13 if strict else 2.e-12,hmax=.0008 if strict else .003)
    print(path.name,len(x),'rows',round(time.monotonic()-tick,2),flush=True)
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='fit':
        for s in ['fit','select']:
            for f in ('near','wide'):go(f,s,True)
        learner.BASE=folder
        rules=learner.train_b()
        with open(folder/'freeze/rules.json','w') as stream:json.dump(rules,stream,sort_keys=True,indent=2)
        for f,b in rules.items():
            for t,ms in b.items():
                print(f,t,[(k,r['action'],r['mask'],len(r['table']),round(1e9*r['mse_select']**.5,4)) for k,r in ms.items()])
    elif mode=='old':
        for f in ['near','wide','A']:
            for strict in (False,True):go(f,'test',False,strict)
        go('A','transfer')
    elif mode=='new':
        for line in (folder/'freeze/locked.sha256').read_text().splitlines():
            digest,f=line.split();assert hashlib.sha256((BASE/f).read_bytes()).hexdigest()==digest,f
        for f in ('near','wide'):
            for strict in [False,True]:go(f,'test',True,strict)
    else:raise ValueError(mode)

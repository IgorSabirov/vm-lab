import adaptive,sys,time,numpy as np
from simulate import BASE,prep
from pathlib import Path
from scipy.integrate._ivp.rk import DOP853
import ctypes as c
folder=BASE/'guard'/'data'
folder.mkdir(exist_ok=True,parents=True)
def accurate(x,delta,n,action,strict=False):
    coeff=np.concatenate([DOP853.A.ravel(),DOP853.B,DOP853.E5[:12],DOP853.E3[:12]])
    assert DOP853.E5[12]==DOP853.E3[12]==0
    dll=c.CDLL(str(BASE/'guarded.so'))
    mat=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
    dll.adaptive.argtypes=[c.c_int,mat,c.c_double,c.c_double,c.c_double,c.c_int,c.c_int,c.c_int,mat,mat,mat]
    cap=n*2+8;T=np.full((len(x),7,cap),np.nan);V=np.zeros((len(x),n))
    tol,hmax=(1.e-13,.0008) if strict else (2.e-12,.003)
    assert dll.adaptive(len(x),x,delta,tol,hmax,n,action,cap,T,V,coeff)==0
    assert (V>0).all() and (np.diff(T[:,0,:n])>0).all()
    return T,V
def go(prefix,f,s,strict):
    y=np.load(BASE/'refined'/'data'/f'{prefix}{f}_{s}_250.npz')
    x,d=y['x'],float(y['delta'])
    n=25 if f=='A' else 7
    tick=time.monotonic()
    if strict:x=np.ascontiguousarray(x[::8])
    T,V=zip(*(accurate(x,d,n,a,strict) for a in range(1 if f=='A' else 6)))
    path=folder/f'{prefix}{f}_{s}_{1 if strict else 250}.npz'
    np.savez_compressed(path,x=x,delta=d,events=np.array(T),v=np.array(V),solver='DOP853 + reversal guard',rtol=1.e-13 if strict else 2.e-12,hmax=.0008 if strict else .003)
    print(path.name,len(x),'rows',round(time.monotonic()-tick,2),flush=True)
    if strict:
        r=np.load(folder/f'{prefix}{f}_{s}_250.npz')
        e=np.diff(r['events'][:,::8,0,:n]-np.array(T)[:,:,0,:n],axis=-1,prepend=0.)
        print('max interval discrepancy ns',np.max(abs(e))*1e9,flush=True)
if __name__=='__main__':
    for prefix,f,s in [('', 'near','test'),('','wide','test'),('old_','near','test'),('old_','wide','test'),('old_','A','test'),('old_','A','transfer')]:
        for strict in [False,True]:go(prefix,f,s,strict)

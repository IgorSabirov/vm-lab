"""One continuous four-way run (A,S at each gravity setting), no state resets."""
import argparse, ctypes as C, os, numpy as np
from pathlib import Path
from time import perf_counter
root=Path(__file__).resolve().parents[1]
lib=C.CDLL(str(root/'src/step.so'))
lib.init(int(os.environ.get('NT','8')))
f=C.c_double; i=C.c_int; p=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS'); ip=np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
lib.run.argtypes=[f,f,i,f,i,ip,p,p,p,p,p,p,i,i]
lib.mutual.argtypes=[i,i,p,p]
M=65536
def setup():
    r=np.argwhere(np.indices((64,64,32)).sum(axis=0)%2==0)
    r[:,0]-=12;r[:,:2]=(r[:,:2]+32)%64-32
    ix=np.arange(M,dtype=np.int32);w=np.full(M,.12)
    for ax in (0,1):
        b=r[:,ax]==-32;part=r[b].copy();part[:,ax]+=64;w[b]*=.5
        r=np.r_[r,part];ix=np.r_[ix,ix[b]];w=np.r_[w,w[b]]
    assert np.allclose(np.bincount(ix,weights=w),.12)
    return ix,np.ascontiguousarray(np.vstack([r.T*.025,w]))
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('name')
    parser.add_argument('--g',type=float,default=1.)
    parser.add_argument('--ms',type=float,default=2)
    parser.add_argument('--sub',type=float,default=10)
    parser.add_argument('--seconds',type=float,default=37)
    parser.add_argument('--cut',type=int,default=0)
    args=parser.parse_args()
    print(args,flush=True)
    t0=perf_counter()
    g=6.67430e-11*args.g
    init=np.load(root/'inputs/writesym.npz')
    z=np.r_[init['x0'],init['v0']]
    img=z.reshape(2,3,64,64,16)
    assert np.array_equal(img,img[:,:,:,(-np.arange(64))%64,:]*np.array([1,-1,1])[None,:,None,None,None])
    ix,r=setup()
    stat=np.zeros(3*M)
    if g:
        out=np.zeros_like(r[:3]);lib.mutual(len(ix),0,r,out)
        stat[:]=g*np.concatenate([np.bincount(ix,weights=v) for v in out])
    h=args.ms/1000; n=int(np.ceil(args.seconds/h)); every=round(.1/h)
    # Integrate acceleration against the tent kernel and the endpoint velocity kernel.
    A=np.array([(-np.arange(8,dtype=float))**j for j in range(8)])
    coef=np.linalg.solve(A,np.array([[(1+(-1)**j)/((j+1)*(j+2)),(-1)**j/((j+1)*(j+2))] for j in range(8)]))
    ev=np.full((64,7,4),np.nan);en=np.full((n//every+1,8),np.nan)
    c=lib.run(g,h,n,args.sub*1e-6,len(ix),ix,r,stat,z,coef.T.copy(),ev,en,every,args.cut)
    print('count',c,'elapsed s',perf_counter()-t0,'first fs',ev[0,:,1]*1e15,'last fs',ev[c-1,:,1]*1e15,flush=True)
    if args.seconds>=37: assert c==64 and np.isfinite(ev).all()
    assert np.isfinite(en[0,1])
    path=root/'data'/args.name
    np.savetxt(str(path)+'_events.csv',np.c_[np.repeat(np.arange(1,65),7),np.tile(np.arange(1,8),64),ev.reshape(-1,4)],delimiter=',',fmt=['%d','%d']+['%.17g']*4,header='cycle,meter,tA_s,A_minus_S_s,vA_rad_s,vS_minus_vA_at_tA_rad_s',comments='')
    np.savetxt(str(path)+'_state.csv',en[np.isfinite(en[:,0])],delimiter=',',fmt='%.13g',header='t_s,E_free_J,E_cross_J,E_correction_proxy_J,peak_U_m,peak_wA_m,peak_dw_m,P_cross_W',comments='')
if __name__=='__main__':main()

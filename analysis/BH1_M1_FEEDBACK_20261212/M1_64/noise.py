from model import *
import subprocess as sp, pandas as pd, tempfile, multiprocessing as mp
r=root/'results'
sp.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fPIC','-shared',str(root/'early.cpp'),'-o',str(root/'early.so')],check=True)
pre=ct.CDLL(str(root/'early.so')).pre
pre.argtypes=[arr,ct.c_int,ct.c_double,arr,arr];pre.restype=ct.c_int
base=7.9119288929
d0=5.123994043826306e-6
def sig(n,c):
 w,e=prep(n,c);v=prep(n,'A')[1][5,2];t=e[5,1]
 return (cycle(w,t,v,jitter=1.e-5)[0]-cycle(w,t,v,jitter=-1.e-5)[0])/2.e-5
cal=sig(2048,'A');sd=5.e-9/cal
rng=np.random.default_rng(641275)
N=256
xx=rng.normal(size=(N,2,70))*sd
def prior(W,d,noise):
 v=np.empty(12);assert pre(W,len(W),base*(1+d),noise,v)==0
 return v.reshape(6,2)
def reading(e):
 u,v=e.T
 return score(v[5],v[0],v[2]),u[5]/u[0]-5.99231299-4.0751456656503278*(u[2]/u[0]-2.9979200566502779)
def task(j):
 pair=[]
 for k,(c,d) in enumerate([('A',0.),('C',d0)]):
    z=xx[j,k];w,e=prep(2048,c)
    W=w+(prep(2048,c+'plus')[0]-prep(2048,c+'minus')[0])*(z[0]/2e-5)
    e=prior(W,d,z)
    pair.append((W,e))
 report=[]
 for k,(w,e) in enumerate(pair):
    bank=e[:5,1].copy();bank[[0,2]]=pair[1-k][1][[0,2],1]
    z=chain(None,'AC',step=1.6e-4,init=(w,e[5,0],e[5,1],bank,0.),noise=xx[j,k,6:])
    report.append([*reading(e),e[5,0],e[5,1],z[0,6],z[0,7],np.sum(z[1:,7]),*z[:,10]])
 return report
def offsets(inputs):
 n,c,d=inputs
 with tempfile.TemporaryDirectory() as tmp:
    D=Path(tmp)
    def get(off):
        sp.run([str(root/'noise_wave'),str(D/'j'),str(n),str(.45 if c=='C' else 0),str(d),str(off),'7.4','3.5'],check=True,cwd=D)
        return np.fromfile(D/'j.incident')
    w=get(0.);dw=(get(1e-5)-get(-1e-5))/2.e-5
    e0=prior(w,d,np.zeros(6));zeros=np.r_[reading(e0),e0[-1,0]]
    jac=[]
    for i in range(6):
        vals=[]
        for s in (-1,1):
            delta=1.e-5*s
            noise=np.zeros(6);noise[i]=delta
            e=prior(w+dw*noise[0],d,noise)
            vals.append(np.r_[reading(e),e[-1,0]])
        jac.append((vals[1]-vals[0])/2.e-5)
    assert (zeros[0]>0)==(c=="C") and (zeros[1]>0)==(c=="C")
    assert 0<abs(zeros[0])<1e-5 and abs(zeros[1])<2e-6
    sigmas=np.linalg.norm(jac,axis=0)*sd
    m=e0[:,0]
    time_weights=np.array([(4.0751456656503278*m[2]-m[5])/m[0]**2,-4.0751456656503278/m[0],1/m[0]])
    stamp=np.linalg.norm(time_weights)*5e-9
    return [n,c,d,*zeros,*sigmas,stamp,*np.ravel(jac)]
if __name__=='__main__':
 sp.run(['g++','-O3','-ffp-contract=off',str(root/'waves/wave.cpp'),'-o',str(root/'noise_wave')],check=True)
 print('cal',cal,sd,flush=True)
 a=[(2048,c,s*d) for c in 'AC' for d in [3e-6,3e-5,7e-5,1.5e-4,3e-4,6e-4,9e-4] for s in [-1,1]]
 with mp.Pool(4) as pool:
    offsets_data=pool.map(offsets,a)
    off=pd.DataFrame(offsets_data,columns='N case d D timeMargin t6 sd_D sd_T sd_t6 stamp'.split()+[f'{k}{i+1}' for i in range(6) for k in ['dD','dT','dt6']])
    off.to_csv(r/'noise_initial.csv',index=False)
    print('SNR min D T stamp',min(abs(off.D)/off.sd_D),min(abs(off.timeMargin)/off.sd_T),min(abs(off.timeMargin)/off.stamp),flush=True)
    data=np.array(pool.map(task,range(N),chunksize=2))
 (root/'noise_wave').unlink()
 np.savez_compressed(r/'noise_raw.npz',jitter=xx,trajectories=data,calibration=cal,sd=sd)
 print('counts E,T, after swap bit, later 1s',[(data[:,:,i]>0).sum(axis=0) for i in (0,1,5,6)],flush=True)
 z=(data[:,1,7:]-data[:,0,7:])*1e9
 f=pd.DataFrame(dict(tick=np.arange(7,71),mean_ns=z.mean(axis=0),sd_ns=z.std(axis=0,ddof=1),q025=np.quantile(z,.025,axis=0),q975=np.quantile(z,.975,axis=0),above0=(z>0).sum(axis=0)))
 f.to_csv(r/'noise.csv',index=False)
 print(f.head(),f.tail())

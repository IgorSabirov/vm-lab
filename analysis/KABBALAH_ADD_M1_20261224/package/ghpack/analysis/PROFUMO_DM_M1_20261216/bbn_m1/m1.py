import ctypes as ct, numpy as np,json
from pathlib import Path
from scipy.optimize import root
from wall import save
lib=ct.CDLL('./mechanical.so')
arr=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
lib.run.argtypes=[arr]+[ct.c_double]*4+[ct.c_int,arr]
lib.run.restype=ct.c_double
C=json.loads(Path('inputs/cycle.json').read_text())
y0=np.array(C['y'])
T=C['T']
w=2*np.pi/T
idx=np.array([0,2,5,8,9,10,13])
dup=[0,1,2,2,2,5,5,5,8,9,10,10,10,13,13,13]
mag=np.array([.001,1.,1.,.01,8.,8.,8.])
loads=dict(A=(0.,0.),matched=(.1,.1*w*w),mass_only=(.1,0.))
def run(x,label,dt,span=.69,n=1):
    grid=np.empty((n,16))
    t=lib.run(np.ascontiguousarray(x),*loads[label],dt,span,n,grid)
    if n==1:
        assert t<.68 and grid[0,9]>0
        return t,grid[0]
    return grid
def expand(q):
    x=np.zeros(16)
    x[idx]=q*mag
    return x[dup]
def orbit(tag,dt):
    def res(q):
        y=expand(q)
        t,z=run(y,tag,dt)
        return (z-y)[idx]/mag
    sol=root(res,y0[idx]/mag,tol=1e-10)
    err=max(abs(res(sol.x)))
    assert err<2e-9, (tag,err)
    x=expand(sol.x)
    t,z=run(x,tag,dt)
    u=run(x,tag,dt,t,2048)
    # Floquet multipliers on the full positive central-tick section.
    sc=np.array([.001]+[1.]*7+[.01]+[8.]*7)
    def column(i):
        d=np.eye(16)[i]*sc[i]*1.e-5
        return np.delete((run(x+d,tag,dt)[1]-run(x-d,tag,dt)[1])/(2e-5*sc),1)
    J=np.column_stack([column(i) for i in range(16) if i!=1])
    R=max(abs(np.linalg.eigvals(J)))
    return x,t,err,u,R
if __name__=='__main__':
    records=[];events=[];spectra=[]
    for us in [160,80,40]:
        dt=us*1.e-6
        for label in loads:
            x,period,err,u,R=orbit(label,dt)
            if label=='A': assert abs(period-T)<1e-6
            # Same unforced state at release on each support, and a paired probe on each cycle.
            vals={}
            for mode in ('common','common_kick','cycle','cycle_kick'):
                y=(y0 if mode.startswith('common') else x).copy()
                if mode.endswith('kick'): y[13]+=.35; y[14]-=.35
                vals[mode]=[]
                time=0.
                for tick in range(1,7):
                    p,y=run(y,label,dt)
                    time+=p
                    vals[mode].append(time)
                    events.append(dict(step_us=us,load=label,mode=mode,tick=tick,time=time,period=p,x=y[0],u=y[8],omega=y[9]))
            amp=2*np.abs(np.fft.rfft(u[:,0])/len(u))
            for j in (1,3,5,7):
                wave=1j*w*j
                z=1.2232*(wave**2+.047*wave+9.81/.35)
                m,k=loads[label]
                spectra.append(dict(step_us=us,load=label,harmonic=j,amplitude_m=amp[j],Zdiff_ref_N_m=(k-m*(j*w)**2),Zrel_ref=abs((k-m*(j*w)**2)/z)))
            rec=dict(step_us=us,load=label,T=period,Tshift_ns=(period-T)*1.e9,common1_ns=1e9*(vals['common'][0]-T),common6_ns=1e9*(vals['common'][-1]-6*T),kick1_ns=1e9*(vals['cycle_kick'][0]-vals['cycle'][0]),kick6_ns=1e9*(vals['cycle_kick'][-1]-vals['cycle'][-1]),x1_mm=1e3*amp[1],x3_um=1e6*amp[3],max_mult=R,shooting_res=err)
            print(rec,flush=True); records.append(rec)
            if us==40:np.savetxt('out/orbit_'+label+'.csv',np.column_stack([np.arange(1,len(u)+1)*period/len(u),u]),delimiter=',',header='time,x,qC,qA1,qA2,qA3,qB1,qB2,qB3,u,vC,vA1,vA2,vA3,vB1,vB2,vB3',comments='')
    save('m1.csv',records); save('ticks.csv',events); save('harmonics.csv',spectra)

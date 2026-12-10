from threshold import *
from full import library,vec,ivec,I,F
native=library('wave').evolve
native.argtypes=[vec,ivec,I,I,I,F,F,F,I,vec,ivec,vec,ivec,I];native.restype=I
def move(y,s,T,h,gain=1.,passive=False):
    steps=int(T/h);last=np.empty(8);end=np.empty(3,np.int32);e=np.empty(int(2*T)+24);ids=np.empty(e.size,np.int32)
    count=native(np.ascontiguousarray(y),np.ascontiguousarray(s,np.int32),1,0,steps,h,T-steps*h,gain,int(passive),last,end,e,ids,len(e))
    if count<0:raise RuntimeError
    return last,end,[e[:count][ids[:count]==i] for i in range(3)]

def locked_rail(phase,h):
    y,s=on_orbit(phase,h)
    u=4*y[2:5]; force=s*(1-np.array([.1,0,.1])*u*u/(1+u*u))-y[5:]
    load=-np.dot([.00008,.024,.05592],force)/.92
    drag=-.38*y[0]/.92
    return y[0],load+drag,load,drag,y[2],y[5],s[0],s[1]

def replay(job):
    ph,d,offset,duration=job
    h=.025;P=orbit(h)[2]
    y,s=state(ph,d,h)
    # Measured unperturbed rail waveform advanced or delayed during an integer number of cycles.
    a,b=on_orbit(ph+offset,h);a=a.copy();b=b.copy()
    a[[2,5]]=y[[2,5]];b[0]=s[0]
    a,b,_=move(a,b,duration*P,h,passive=True)
    z,ds=on_orbit(ph,h);z=z.copy();ds=ds.copy()
    z[[2,5]]=a[[2,5]];ds[0]=b[0]
    _,_,ev=move(z,ds,750*P,h,passive=True)
    label,resid=verdict(ev,P,750)
    return [ph,d,offset,duration,label,resid]

def gain(job):
    ph,d,start,width,g=job
    h=.025;P=orbit(h)[2];y,s=state(ph,d,h)
    # Wait for a chosen window of nominal B phase in the first period.
    wait=(start-ph)%1
    y,s,_=move(y,s,wait*P,h)
    y,s,_=move(y,s,width*P,h,gain=g)
    _,_,ev=move(y,s,750*P,h)
    label,resid=verdict(ev,P,750)
    return [ph,d,start,width,g,label,resid]

def full_impulse(job):
    ph,d,start,width,dv=job
    h=.025;P=orbit(h)[2];y,s=state(ph,d,h)
    y,s,_=move(y,s,((start-ph)%1)*P,h)
    # Opposite external impulses on the physical rail. Absolute slider speeds are continuous.
    for jump,dt in [(dv,width*P),(-dv,750*P)]:
        y[0]+=jump;y[5:8]-=jump
        y,s,ev=move(y,s,dt,h)
    label,resid=verdict(ev,P,750)
    return [ph,d,start,width,dv,label,resid]
def save(name,fn,jobs,cols):
    with ThreadPoolExecutor(6) as ex:out=pd.DataFrame(ex.map(fn,jobs),columns=cols.split())
    out.to_csv(D/(name+'.csv'),index=False)
    assert out.err.max()<.001,out.loc[out.err.idxmax()]
    return out

if __name__=='__main__':
    rail=pd.DataFrame([[p,*locked_rail(p,.025)] for p in np.arange(2048)/2048],columns='phase V acceleration load drag qB vB sB sA'.split());rail.to_csv(D/'rail.csv',index=False)
    test=[(.018,.018),(.28,.018),(.28,.01965),(.28,.01960)]
    r=save('replay',replay,[(f,d,x,k) for f,d in test for x in [-.08,-.04,-.02,-.01,0,.01,.02,.04,.08] for k in [1,3]],'phase delay waveform_shift periods label err')
    print(r.query('periods==1').pivot(index=['phase','delay'],columns='waveform_shift',values='label').to_string(),flush=True)
    fields=save('windows',gain,[(f,d,t,1/16,g) for f,d in test for t in np.arange(16)/16 for g in [0,1,2]],'phase delay window width gain label err')
    print(fields.query('phase==.28 and gain==0').pivot(index='delay',columns='window',values='label').to_string(),flush=True)
    out=save('impulses',full_impulse,[(f,d,t,1/16,dv) for f,d in test[1:] for t in np.arange(8)/8 for dv in [-.01,0,.01]],'phase delay window width dv label err')
    print(out.query('dv==.01').pivot(index='delay',columns='window',values='label').to_string(),flush=True)

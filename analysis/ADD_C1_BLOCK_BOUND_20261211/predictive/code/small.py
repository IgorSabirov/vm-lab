from common import *
r=np.load(out/'taylor.npz')['series'][-1]
def jac(k):
    return np.concatenate([read(r[:3,...,1],k),read(r[3:,...,2],k),-np.sqrt(6)*read(r[3:,...,3],k)]).T
v=null(jac(6))
w=v/max(abs(v[-2:]))*.8/np.sqrt(6)
def points(eps):
    z=np.array([X[-1,0],X[-1,1],X[-1,4],eps**2,eps**2,0,0],dtype=np.longdouble)+np.array([1.,-1.])[:,None]*eps**3*w
    x=np.empty((2,7),dtype=np.longdouble);x[:,0]=z[:,0]
    for i in range(2):
        s=z[:,3+i];c3=z[:,5+i]
        q=np.sqrt(6)*c3/s**1.5
        assert max(abs(q))<1.
        theta=np.arccos(q)/3
        diff=np.sqrt(2*s[:,None]/3)*np.cos(theta[:,None]+np.arange(3)*2*np.arccos(np.longdouble(-1))/3)
        assert np.max(abs((diff**3).sum(axis=1)-c3))<1.e-15
        x[:,1+3*i:4+3*i]=z[:,1+i,None]+np.sort(diff)
    return x
hs=np.array([.005,.0025,.00125,.000625],dtype=np.longdouble)
xx=np.array([points(h) for h in hs])
with tempfile.TemporaryDirectory() as tmp:
    so=Path(tmp)/'cubic.so'
    cpp=Path(tmp)/'wide.cpp';cpp.write_text(Path(__file__).with_name('midpoint.cpp').read_text().replace('const double *x,double *out','const long double *x,long double *out'))
    subprocess.run(['g++','-O3','-std=c++17','-shared','-fPIC','-fopenmp',str(cpp),'-o',str(so)],check=True)
    lib=c.CDLL(str(so))
    lib.check.argtypes=[np.ctypeslib.ndpointer(np.longdouble,flags='C_CONTIGUOUS')]*2
    traj=np.empty((len(hs),3,2,24,2),dtype=np.longdouble)
    for x,y in zip(xx,traj):assert not lib.check(x,y)
np.savez_compressed(out/'small.npz',h=hs,points=xx,w=w,period_speed=traj)
rows=[]
for k in [6,7,0]:
    last=None
    for h,yy in zip(hs,traj):
        d=read(yy[:,0]-yy[:,1],k);err=max(rms(d[:-1]-d[-1]));mag=rms(d[-1])
        status=classify(mag,err)
        slope=np.log2(last/mag) if last and status=='different' else ''
        rows.append([k or 'Y',h,mag,err,status,slope,2*h**3*rms(jac(k)@w),mag/h**3])
        last=mag if status=='different' else None
write('small.csv','map eps rms_ns control_ns status slope predicted_leading_ns scaled',rows)

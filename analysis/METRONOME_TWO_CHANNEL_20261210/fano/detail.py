"""Convergence, direct sinusoidal force and local complex pole fits."""
import csv
from ctypes import CDLL,c_double,c_int
import numpy as np
from scipy.optimize import minimize_scalar
from spectrum import root,get,p,ptr

def split(a):
    total,t,r=a
    return (abs(t/r),np.angle(t/r,deg=True),20*np.log10(abs(total)/np.hypot(abs(t),abs(r))))

def angles(mod,f):
    z=np.exp(2j*np.pi*f*mod.P/mod.n)
    v=np.zeros(14,complex)
    for c in mod.coeff:v=(c[:,:14]@v+c[:,14]+z*c[:,15])/z
    return np.linalg.solve(np.eye(14)-mod.D/z**mod.n,v)

def direct(mod,f,strength):
    z=angles(mod,f);n=38400
    lib=CDLL(str(root/'validate.so'))
    lib.nonlinear.argtypes=[ptr,ptr,c_double,c_double,c_int,c_double,c_double,c_double,ptr]
    traces=[]
    for dx,quad in ((z.real,0.),(z.imag,-np.pi/2)):
        outs=[]
        for sign in (-1,1):
            out=np.empty((n,2))
            lib.nonlinear(p(mod.hist[0].copy()),p(dx.copy()),mod.r,mod.P,n,f,sign*strength,quad,p(out))
            outs.append(out)
        traces.append((outs[1]-outs[0])/(2*strength))
    ph=np.exp(-2j*np.pi*f*np.arange(n)*mod.P/n)
    total,rot=np.mean((traces[0]+1j*traces[1])*ph[:,None],axis=0)
    return np.array([total,total-rot,rot])

def fit(mod,rad):
    rows=[]
    centers=sorted([(abs(np.angle(x))/(2*np.pi*mod.P),-np.log(abs(x))/(2*np.pi*mod.P)) for x in mod.mu if .016<np.angle(x)/(2*np.pi*mod.P)<.04])
    for lo,hi in ((-.060,-.008),(-.050,-.015)):
        s=np.linspace(lo,hi,151); y=mod(s+5/mod.P)[:,0]
        train=np.arange(len(s))%3!=1; test=~train
        for tag,poles in [('smooth',[]),('one-low',[centers[0]]),('one-high',[centers[1]]),('two',centers),('two+neutral',centers+[(0.,0.)])]:
            A=np.column_stack([np.ones(len(s)),s]+[1/(s+fr-1j*width) for fr,width in poles])
            c=np.linalg.lstsq(A[train],y[train],rcond=None)[0];pred=A@c
            err=np.linalg.norm((pred-y)[test])/np.linalg.norm(y[test])
            rows.append(dict(radius=rad,detuning_low=lo,detuning_high=hi,model=tag,
                    relative_heldout_complex_rms=err,at_min_rel=abs((pred-y)[np.argmin(abs(y))])/min(abs(y))))
    return rows

def save(name,rows):
    with (root/'data'/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':
    summary=[];fits=[]; checks=[]
    for rad in (70,85):
        for panels,steps,eps in ((192,19200,.0001),(384,38400,.0004),(768,38400,.001)):
            m=get(rad,panels,steps,eps); center=5/m.P
            opt=minimize_scalar(lambda x:abs(m([x])[0,0]),bounds=(center-.049,center-.023),method='bounded',options={'xatol':1e-9})
            f=opt.x; a=m([f])[0,:3]; ratio,phase,db=split(a)
            summary.append(dict(radius=rad,panels=panels,steps=steps,fd_eps=eps,period=m.P,drive_Hz=f,detune=f-center,
                total=abs(a[0]),T=abs(a[1]),R=abs(a[2]),ratio=ratio,phase=phase,dB=db,
                coherence_term=2*np.real(a[1]*a[2].conj()),neutral_err=min(abs(m.mu-1)),max_shadow_multiplier=max(abs(m.shadow))))
            if panels==768:
                fits+=fit(m,rad)
                for delta in (.001,.0005):
                    b=direct(m,f,delta)
                    checks.append(dict(radius=rad,strength_uNm=delta,frequency=f,
                        total_ratio=abs(b[0]/a[0]),T_ratio=abs(b[1]/a[1]),R_ratio=abs(b[2]/a[2]),relative_complex_error_total=abs(b[0]/a[0]-1),**dict(zip(['path_ratio','phase','db'],split(b)))))
    save('minima.csv',summary); save('direct_check.csv',checks); save('fits.csv',fits)

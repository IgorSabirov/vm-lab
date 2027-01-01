"""Frequency-domain passive calibration, separate from the running clock."""
import numpy as np, pandas as pd
from scipy.optimize import root
from pathlib import Path
import sys
out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
D=1.7175358711063665/2; O=.9464839304674387/2
J=.0086*.027**2+.019*.025**2
def P(z):return np.log(np.maximum(z-1.,1e-100)/(z+1))/6+np.sqrt(2)/3*np.arctan(z/np.sqrt(2))
def setup(N,model,deep):
    h=D/N
    nl=N if model=='B' else int(round(deep/h)); nr=round(O/h)
    x=np.arange(-nl+1,nr)*h
    lo=np.ones_like(x);hi=lo*1e5
    for _ in range(75):
        z=(lo+hi)/2
        inside=P(z)<P(2)+x
        lo=np.where(inside,z,lo);hi=np.where(inside,hi,z)
    V=(1+z*z-2/(z*z))*(15/4+35/(4*z*z)+4.5/z**4)
    if model[0]=='C':
        V+=float(model[1:])*np.sin(np.pi*np.clip((-x-D)/.6,0,1))**4
    diag=2+h*h*V
    def mat(s):
        e=(s*h)**2
        rl=0 if model=='B' else np.exp(-2*np.arcsinh(h*s*.5))
        for d in diag[:nl-1]: rl=1/(d+e-rl)
        rr=0
        amp=1
        for i in range(nr-1,0,-1):
            rr=1/(diag[nl-1+i]+e-rr)
            if i<=int(.2/h):amp=amp*rr
            elif i==int(.2/h)+1:amp=1+(.2/h-int(.2/h))*(rr-1)
        Z=(diag[nl-1]+e-rr-rl)/h
        k=s*s+(3e-6*s+.0002428*9.81)/J
        b=.0012*s/np.sqrt(J)
        a=Z+.6*s
        return k*a+b*b, np.stack([a,-b,b*amp,k*amp],axis=-1)
    return mat
rows=[]
for N in [256,512,1024]:
 for case in ['A','B','C0','C0.3','C0.45','C0.6']:
    F=setup(N,case,6.)
    def res(p):
        det,_=F(complex(*p))
        return [det.real,det.imag]
    r=root(res,[-.1,11.45],tol=1e-11)
    p=complex(*r.x)
    for radius in [.005,.0025]:
        ofs=radius*np.exp(2j*np.pi*np.arange(48)/48)
        det,adj=F(p+ofs)
        H=(adj/det[:,None]).reshape(-1,2,2)
        R=(H*ofs[:,None,None]).mean(axis=0)
        vals=np.linalg.svd(R,compute_uv=False)
        ratio=vals[1]/vals[0]
        winding=np.angle(np.roll(det,-1)/det).sum()/(2*np.pi)
        der=(det/ofs).mean()
        r0=(F(p)[1]/der).reshape(2,2)
        err=np.linalg.norm(R-r0)/np.linalg.norm(R)
        rows.append([N,case,radius,p.real,p.imag,abs(F(p)[0]),winding,abs(der),*vals,ratio,err,*R.flatten()])
pd.DataFrame(rows,columns='N case radius re_s im_s residual winding abs_derivative sigma1 sigma2 ratio relerr R11 R12 R21 R22'.split()).to_csv(out/'residues.csv',index=False)
print(pd.read_csv(out/'residues.csv').iloc[-10:,:12].to_string(index=False))

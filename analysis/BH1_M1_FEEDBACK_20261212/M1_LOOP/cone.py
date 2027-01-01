"""Reconstruct the local drive from field layers in a limited causal interval, without the inner sector."""
import sys
from pathlib import Path
import numpy as np,pandas as pd,math
from scipy.optimize import brentq
p=Path(sys.argv[1]);out=Path(sys.argv[2])
def phi(z):return np.log1p(-2/(z+1))/6+np.sqrt(2)*np.arctan(z/np.sqrt(2))/3
audit=[]
for n in [1024,2048,4096,8192]:
 for f in 'AC':
    prefix=p/(str(n)+f)
    dat=np.fromfile(str(prefix)+'.layers',np.float64).reshape(2,-1)
    with open(str(prefix)+'.incident') as fp:
        h,k=map(float,fp.readline().split())
        incoming=np.loadtxt(fp)
    pos=math.ceil(2.15/h)
    first=pos-math.ceil(.58/h)
    a,wave=dat[:,first:].copy()
    b=np.zeros_like(a)
    j=pos-first
    x=(np.arange(1,len(b)-1)-j)*h
    lo=np.ones_like(x);hi=lo*1.e6
    for _ in range(84):
        mid=(lo+hi)*.5
        small=phi(mid)-phi(2)<x
        lo=np.where(small,mid,lo);hi=np.where(small,hi,mid)
    z=(lo+hi)/2; f0=(z-1)*(z+1)*(1+2/z**2)
    V=f0*(3.75+8.75/(z*z)+4.5/z**4)
    weights=np.exp(-.5*h*h*V)
    # At tick 6 the damping coefficient is 0.6. Invert just the contact of the preceding step.
    prev=(wave[j]-.5*weights[j-1]*(a[j-1]+a[j+1]))/h*(1.3/.7)
    outdrive=[prev]
    for kstep in range(math.ceil(.566/h)+2):
        b[1:-1]=weights*(wave[2:]+wave[:-2])-a[1:-1]
        new=(b[j]-a[j])/(2*h)
        outdrive.append(new)
        b[j]-=h*.6*(new/1.3)
        a,wave,b=wave,b,a
    dx=np.abs(np.asarray(outdrive)-incoming[:len(outdrive)])
    audit.append([n,f,h,j*h,len(a),len(outdrive),dx[0],dx.max(),np.abs(incoming[:len(outdrive)]).max()])
df=pd.DataFrame(audit,columns='N field h left_range points samples error0 max_error scale'.split())
df.to_csv(out/'cone.csv',index=False)
print(df.to_string(index=False))
assert (df.max_error<1.e-10).all()

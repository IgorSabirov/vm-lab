"""Independent angular quadrature and photon pair reconstruction, no generator imports."""
from scipy.special import roots_legendre, xlogy
import numpy as np
from pathlib import Path
import csv,sys
out=Path(sys.argv[1])
def table(name,rows):
    with (out/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
m0=134.9768
E=np.hypot(344.,139.57039)
b2=1-(m0/E)**2
b=np.sqrt(b2)
L=np.arctanh(b)/b
A=b2*L-(L-1)/b2
B=-.5*(1-b2)*(L-(L-1)/b2)
def integrate(n):
    z,w=roots_legendre(n)
    z=z[:,None];w=w[:,None]/(4*n)
    a=np.deg2rad(15.)
    phi=(.5+np.arange(2*n))*np.pi/n
    x=np.sqrt(1-z*z)*np.cos(phi)
    y=np.sqrt(1-z*z)*np.sin(phi)
    f=lambda v:1+.2*(3*v*v-1)/2
    f1,f2=f(z*np.cos(a)+x*np.sin(a)),f(z*np.cos(a)-x*np.sin(a))
    signals={'SD':f(z)**2,'iso':np.ones_like(z),'phase0':(f1+f2)**2/2,'phasepi':(f1-f2)**2/2}
    res={}
    avg=lambda h:np.sum(w*np.broadcast_to(h,x.shape))
    for k,h in signals.items():
        norm=avg(h)
        res[k]=dict(raw_normalization=norm,uy2=avg(y*y*h)/norm,
                    zprod1234=avg((B+(A-B)*z*z)**2*h)/norm)
    p=signals['phase0']/res['phase0']['raw_normalization']
    q=signals['phasepi']/res['phasepi']['raw_normalization']
    info=avg(xlogy(p,2*p/(p+q))+xlogy(q,2*q/(p+q)))/(2*np.log(2))
    accuracy=.5*avg(np.maximum(p,q))
    assert abs(res['phasepi']['uy2']-1/7)<1e-10
    return res,dict(n=n,I_phase_bits=info,bayes_accuracy=accuracy)
grows=[];theory=[]
for n in [64,128,256,512,1024]:
    th,s=integrate(n)
    grows.append(s)
    for k in th:theory.append(dict(n=n,mode=k,**th[k]))
table('information.csv',grows);table('quadrature.csv',theory)
print(theory[-4:],grows[-1])
def reconstruct(k):
    # For equal masses both photon pairs sum to E. Pick the partner
    # of photon 0 by energy alone, independently of mass minimization.
    r=abs(k[:,0,0,None]+k[:,1:,0]-E).argmin(axis=1)
    inds=np.array([[0,1,2,3],[0,2,1,3],[0,3,1,2]])[r]
    v=np.take_along_axis(k,inds[:,:,None],axis=1)[:,:,1:]
    def normalise(x):
        return x/np.linalg.norm(x,axis=1,keepdims=True)
    u=normalise(v[:,0]+v[:,1])
    n1=normalise(np.cross(v[:,0],v[:,1]))
    n2=normalise(np.cross(v[:,2],v[:,3]))
    return dict(uy2=u[:,1]**2,zprod1234=(k[:,:,3]/k[:,:,0]).prod(axis=1),
                plane_cos2=2*((n1*n2).sum(axis=1))**2-1)
hits=[];pieces=[]
for name,key in [('SD_AB','SD'),('SD_BA','SD'),('iso_AB','iso'),('iso_BA','iso'),('phase_zero','phase0'),('phase_pi','phasepi')]:
    k=np.load(out/(name+'.npz'))['photons']
    z=reconstruct(k)
    for moment,values in z.items():
        mean=values.mean();se=values.std(ddof=1)/np.sqrt(len(values));pred=th[key].get(moment,0.)
        hits.append(dict(name=name,moment=moment,n=len(values),mean=mean,pred=pred,se=se,z=(mean-pred)/se))
    counts,edges=np.histogram(np.sqrt(z['uy2']),bins=np.linspace(0,1,21))
    for l,h,n in zip(edges,edges[1:],counts):pieces.append(dict(name=name,lo=l,hi=h,n=n))
table('moments.csv',hits);table('bins.csv',pieces)


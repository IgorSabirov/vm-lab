from gas import *
from grains import _local
import hashlib
ROOTS=['0m','0p','1m','1p','2m','2p','3m','3p']
def init(tag):
    q=np.load('../contact/inputs/'+tag+'.npz')
    X=q['x'];n=q['n']
    mask=np.linalg.norm(X,axis=2)>1.35
    assert np.all(mask==mask[0]) and mask[0].sum()==66
    return X[:,mask[0]],n
def gas0(tag,b):
    rng=np.random.default_rng([318906,ROOTS.index(tag),b])
    q=rng.normal(size=(13,3))
    return q/np.linalg.norm(q,axis=1)[:,None]*rng.random((13,1))**(1/3)*1.10
def obs(y,n,m=66):
    i=m+np.linalg.norm(y[m:],axis=1).argmin()
    tree=cKDTree(y);k=_local(y,tree,.15,1.35)[0]
    ix=tree.query(y[i],13)[1][1:]
    t,v,u=motifs(y,subset=[i])
    passes=(abs(v@n)>=np.cos(np.deg2rad(12)))&(t>=m).all(1)
    d=np.linalg.norm(y[i]);nn=sum(ix>=m)
    return dict(mid=i-m,dist=d,nn=nn,cls=k[i],D=int(np.any(passes)),nt=int(passes.sum()),
                hitD=int(d<=.3 and nn==12 and np.any(passes)),hitF=int(d<=.3 and nn==12 and k[i]==1))
def exp(tag,b,j,dt=.004):
    X,n=init(tag);a=X[j];p=gas0(tag,b)
    origin=np.zeros(3)
    r=minimize(clear,p.ravel(),args=(a,origin),method='L-BFGS-B',jac=True,options=dict(maxiter=250,ftol=1e-12))
    s=minimize(allcost,r.x,args=(a,origin),method='L-BFGS-B',jac=True,options=dict(maxiter=240,ftol=1e-12))
    y=np.vstack([a,s.x.reshape(-1,3)])
    dmin=cKDTree(y).query(y,2)[0][:,1].min()
    if dmin<.84:F=[y];drift=np.nan
    else:
        v=random_v(y,[351906,ROOTS.index(tag),b])
        F,_,th=run(y,v,dt=dt,blocks=10,save=1,alpha=0.)
        drift=max(abs(th[:,5]-th[0,4]))/len(y)
    key=dict(tag=tag,b=b,j=j,dt=dt,hash=hashlib.sha256(p.tobytes()).hexdigest(),dmin=dmin,drift=drift,
             steric=int(r.success),energy=s.fun,converged=int(s.success))
    out=[dict(**key,frame=-2,**obs(np.vstack([a,p]),n)),dict(**key,frame=-1,**obs(np.vstack([a,r.x.reshape(-1,3)]),n))]
    for k,f in enumerate(F):
        R,h=fit(a,f[:66])
        out.append(dict(**key,frame=k,**obs(f@R+h,n)))
    return out
def batch(name='switch',dt=.004):
    rr=[]
    for tag in ROOTS:
        for b in range(4):
            for j in range(4):rr.extend(exp(tag,b,j,dt))
        print(name,tag,len(rr),flush=True)
        write(name,rr)
if __name__=='__main__':batch()

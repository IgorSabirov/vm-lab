from switch import *
def force(y):
    d=y[66:,None]-y[None]
    r=np.linalg.norm(d,axis=2)
    r[r==0]=1e9
    a=1/r**6
    w=np.where(r<rc,24*a*(2*a-1)/r**2+du/r,0.)
    return (w[:,:,None]*d).sum(1)
def ready(tag,b):
    X,n=init(tag)
    rng=np.random.default_rng([531906,ROOTS.index(tag),b])
    q=rng.normal(size=(13,3))
    p=q/np.linalg.norm(q,axis=1)[:,None]*rng.random((13,1))**(1/3)*1.10
    r=minimize(clear,p.ravel(),args=(X.reshape(-1,3),np.zeros(3)),method='L-BFGS-B',jac=True,options=dict(maxiter=500,ftol=1.e-12))
    y=np.array([np.vstack([a,r.x.reshape(-1,3)]) for a in X])
    v=random_v(y[0],[352906,ROOTS.index(tag),b])
    return y,n,v,int(r.success)
def four(tag,b,dt=.004):
    Y,n,v,ok=ready(tag,b)
    dmin=min(cKDTree(y).query(y,2)[0][:,1].min() for y in Y)
    H=np.stack([force(y) for y in Y])
    out=[]
    for j,y in enumerate(Y):
        if dmin<.84:F=[y];drift=E=np.nan
        else:
            F,_,th=run(y,v,dt=dt,blocks=10,save=1,alpha=0.)
            drift=max(abs(th[:,5]-th[0,4]))/len(y);E=th[0,4]
        key=dict(tag=tag,b=b,j=j,dt=dt,hash=hashlib.sha256(y[66:].tobytes()+v.tobytes()).hexdigest(),dmin=dmin,drift=drift,
             L=np.linalg.norm(np.cross(y,v).sum(0)),E=E,converged=ok,maxforce=np.max(abs(H)),
             mixed=np.max(abs(H[0]+H[3]-H[1]-H[2])),main1=np.max(abs(H[1]-H[0])),main2=np.max(abs(H[2]-H[0])))
        for k,f in enumerate(F):
            R,h=fit(y[:66],f[:66]);out.append(dict(**key,frame=k,**obs(f@R+h,n)))
    return out
def group(name='common',dt=.004):
    rr=[]
    for tag in ROOTS:
        for b in range(4):rr.extend(four(tag,b,dt))
        print(name,tag,len(rr),flush=True)
        write(name,rr)
if __name__=='__main__':group()

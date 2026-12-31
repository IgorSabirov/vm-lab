from switch import *
from functools import partial
def open_cost(q,x,o):
    y=q.reshape(-1,3);m=len(y)
    d=y[:,None]-np.concatenate((y,x))[None]
    r2=np.sum(d*d,axis=2)
    i,j=np.where((r2<rc*rc)&(np.arange(m)[:,None]<np.arange(len(x)+m)))
    r=np.sqrt(np.maximum(r2[i,j],1.e-14));a=1/r**6
    h=((24*a*(1-2*a)/r-du)/r)[:,None]*d[i,j]
    grad=np.zeros_like(y)
    np.add.at(grad,i,h);b=j<m;np.add.at(grad,j[b],-h[b])
    dr=y-o;R=np.linalg.norm(dr,axis=1)
    ex=np.maximum(0,R-3.6)
    return pot(r).sum()+100*ex@ex,(grad+200*ex[:,None]*dr/np.maximum(R[:,None],1e-12)).ravel()
def prep(a,p,outer=False):
    origin=np.zeros(3)
    r=minimize(clear,p.ravel(),args=(a,origin),method='L-BFGS-B',jac=True,options=dict(maxiter=250,ftol=1e-12))
    s=minimize(open_cost if outer else allcost,r.x,args=(a,origin),method='L-BFGS-B',jac=True,options=dict(maxiter=480 if outer else 240,ftol=1e-12))
    return s.x.reshape(-1,3),s.success
def supply(tag,b,g):
    if g==1:return gas0(tag,b)
    rng=np.random.default_rng([319906,g,ROOTS.index(tag),b])
    N=66 if g==2 else 13
    q=rng.normal(size=(N,3))
    r,t=(1.5,2.75) if g==2 else (0.,1.1)
    return q/np.linalg.norm(q,axis=1)[:,None]*(rng.uniform(r**3,t**3,(N,1)))**(1/3)
def one(tag,b,j,dt=.004):
    X,n=init(tag)
    a=X[j];rr=[];ex={}
    for g in (1,2,3):
        p=supply(tag,b,g)
        new,success=prep(a,p,g==2)
        y=np.vstack([new,a]) if g==2 else np.vstack([a,new])
        dmin=cKDTree(y).query(y,2)[0][:,1].min()
        v=random_v(y,[351906 if g==1 else 354906+g,ROOTS.index(tag),b])
        if dmin<.84:F=[y];drift=np.nan
        else:
            F,_,th=run(y,v,dt=dt,blocks=10,save=1,alpha=0.)
            drift=max(abs(th[:,5]-th[0,4]))/len(y)
        key=dict(tag=tag,b=b,j=j,g=g,dt=dt,gas=hashlib.sha256(p.tobytes()).hexdigest(),dmin=dmin,drift=drift,conv=int(success))
        ex['stage'+str(g)]=np.asarray(F)
        for k in [0,8,9,10]:
            if k>=len(F):continue
            f=F[k]
            R,h=fit(y[66:],f[66:]) if g==2 else fit(y[:66],f[:66])
            z=f@R+h
            d=obs(z,n)
            idx=d['mid']+66
            tr,ax,O=motifs(z,subset=[idx])
            ok=(np.abs(ax@n)>=np.cos(np.deg2rad(12)))&(tr>=66).all(1)
            deg=np.rad2deg(np.arccos(np.clip(np.abs(ax@n),0,1)))
            rr.append(dict(**key,frame=k,**d,angle=min(deg[ok],default=np.nan),ctr=np.linalg.norm(z[idx]-z[66:].mean(0))))
        if len(F)<11:break
        a=F[-1,66:] if g==1 else F[-1,:66]
        a=a-a.mean(0)
    return rr,ex
def do(name='two',dt=.004):
    records=[];data={}
    for tag in ROOTS:
        for b in range(4):
            for j in range(4):
                t,e=one(tag,b,j,dt)
                records.extend(t)
                for key,arr in e.items():
                    data[f'{tag}_{b}_{j}_{key}']=arr[[0,-1]]
            print(tag,b,len(records),flush=True)
            write(name,records)
        np.savez_compressed(OUT/(name+'.npz'),**data)
if __name__=='__main__':do()

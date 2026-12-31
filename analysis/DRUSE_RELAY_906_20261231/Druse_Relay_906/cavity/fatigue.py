from validation import *
from itertools import product
def extend(key):
    tag,b,j=key
    pfx=f'{tag}_{b}_{j}'
    with np.load('out/validation.npz') as d:
        a=d[pfx][-1,-13:]
        m=len(d[pfx][-1])-13
    w=np.load('validation/'+tag+'.npz')
    n=w['n'];X=w['x'][0]
    t=phases(X[np.linalg.norm(X,axis=1)<=1.35],n)
    rr=[];out={}
    for g in range(4,16):
        outer=g%2==0
        a=a-a.mean(0)
        rng=np.random.default_rng([319906,g,ROOTS.index(tag),b])
        k=m if outer else 13
        q=rng.normal(size=(k,3))
        l,h=(1.5,2.75) if outer else (0.,1.10)
        p=q/np.linalg.norm(q,axis=1)[:,None]*(rng.uniform(l**3,h**3,(k,1)))**(1/3)
        new,ok=prep(a,p,outer)
        y=np.vstack([new,a]) if outer else np.vstack([a,new])
        dmin=cKDTree(y).query(y,2)[0][:,1].min()
        if dmin<.84:
            print('stop',key,g,dmin,flush=True);break
        v=random_v(y,[354906+g,ROOTS.index(tag),b])
        F,_,th=run(y,v,dt=.002,blocks=10,save=10,alpha=0.)
        f=F[-1]
        R,h=fit(y[m:],f[m:]) if outer else fit(y[:m],f[:m])
        d=obs(f@R+h,n,m=m)
        r=row(tag,b,j,g,f[m:],t,n);add(r,f[m:])
        r.update(nout=m,converged=int(ok),dmin=dmin,drift=max(abs(th[:,5]-th[0,4]))/len(y),hitD=d['hitD'],hitF=d['hitF'],nn=d['nn'],label=d['cls'],dist=d['dist'])
        rr.append(r);out[pfx+'_'+str(g)]=f
        a=f[:m] if outer else f[m:]
    return rr,out
if __name__=='__main__':
    rr=[];dd={}
    with ProcessPoolExecutor(2) as proc:
        for i,(r,x) in enumerate(proc.map(extend,product(ROOTS,[4,5],range(4)))):
            rr+=r;dd.update(x)
            if i%4==3:print(i,len(rr),flush=True);write('fatigue',rr)
    np.savez_compressed(OUT/'fatigue.npz',**dd)

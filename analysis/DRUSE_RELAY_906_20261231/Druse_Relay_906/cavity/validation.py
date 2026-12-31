from triangles import *
from two import prep,supply
from grains import _local
from concurrent.futures import ProcessPoolExecutor
def score13(x):
    i=np.linalg.norm(x-x.mean(0),axis=1).argmin()
    v=np.delete(x,i,axis=0)-x[i];v/=np.linalg.norm(v,axis=1)[:,None]
    return float(np.mean(1+np.min(v@v.T,axis=1)))
def add(r,y):
    a=score13(y);r.update(A=a,blind=int((a>1/24)==(r['j'] in [0,3])))
def evaluate(key):
    tag,b,j=key
    w=np.load('validation/'+tag+'.npz')
    X=w['x'];n=w['n'];mask=np.linalg.norm(X,axis=2)>1.35
    assert np.all(mask[0]==mask) and np.sum(~mask[0])==13
    a=X[j,mask[j]];m=len(a);t=phases(X[0,~mask[0]],n)
    u=gas0(tag,b)
    first=row(tag,b,j,0,u,t,n)
    add(first,u)
    first.update(nout=m,converged=-1,dmin=0,drift=0,hitD=0,hitF=0,nn=0,label=0,dist=0)
    rr=[first];tr=[]
    for g in [1,2,3]:
        if g==2 and m!=66:
            rng=np.random.default_rng([319906,g,ROOTS.index(tag),b])
            q=rng.normal(size=(m,3));p=q/np.linalg.norm(q,axis=1)[:,None]*(rng.uniform(1.5**3,2.75**3,(m,1)))**(1/3)
        else:p=supply(tag,b,g)
        new,ok=prep(a,p,g==2)
        y=np.vstack([new,a]) if g==2 else np.vstack([a,new])
        dmin=cKDTree(y).query(y,2)[0][:,1].min()
        if dmin<.84:break
        v=random_v(y,[351906 if g==1 else 354906+g,ROOTS.index(tag),b])
        F,_,th=run(y,v,dt=.002,blocks=10,save=10,alpha=0.)
        f=F[-1]
        R,h=fit(y[m:],f[m:]) if g==2 else fit(y[:m],f[:m])
        d=obs(f@R+h,n,m=m)
        r=row(tag,b,j,g,f[m:],t,n);add(r,f[m:])
        r.update(nout=m,converged=int(ok),dmin=dmin,drift=max(abs(th[:,5]-th[0,4]))/len(y),hitD=d['hitD'],hitF=d['hitF'],nn=d['nn'],label=d['cls'],dist=d['dist'])
        rr.append(r);tr.append(f)
        a=f[m:] if g==1 else f[:m];a=a-a.mean(0)
    return rr,np.array(tr)
def main():
    from itertools import product
    rr=[];dd={}
    with ProcessPoolExecutor(2) as proc:
        for out,t in proc.map(evaluate,product(ROOTS,[4,5],range(4))):
            r=out[0];rr+=out;dd[f"{r['tag']}_{r['b']}_{r['j']}"]=t
            print(r['tag'],r['b'],r['j'],len(rr),flush=True)
            if len(dd)%4==0:write('validation',rr)
        np.savez_compressed(OUT/'validation.npz',**dd)
    analyze(rr)
def primary():
    data=np.load('out/two.npz')
    rr=[]
    for tag in ROOTS:
        for b in range(4):
            for j in range(4):
                for g in range(4):
                    y=data[f'{tag}_{b}_{j}_stage{g}'][-1,66:] if g else gas0(tag,b)
                    r=dict(tag=tag,b=b,j=j,g=g);add(r,y);rr.append(r)
    write('axial',rr)
if __name__=='__main__':primary();main()

from local import *
def clear(q,x,o):
    y=q.reshape(-1,3);m=len(y)
    d=y[:,None]-np.vstack([y,x])[None]
    r2=np.sum(d*d,axis=2)
    i,j=np.where((r2<1.02**2)&(np.arange(m)[:,None]<np.arange(len(x)+m)))
    r=np.sqrt(np.maximum(r2[i,j],1.e-14))
    h=((r-1.02)/r)[:,None]*d[i,j]
    grad=np.zeros_like(y)
    np.add.at(grad,i,h)
    b=j<m
    np.add.at(grad,j[b],-h[b])
    return .5*np.sum((r-1.02)**2)+.00025*np.sum((y-o)**2),(grad+.0005*(y-o)).ravel()
def cloud(a,o,num,seed):
    rng=np.random.default_rng(seed)
    q=rng.normal(size=(num,3));q=q/np.linalg.norm(q,axis=1)[:,None]*rng.random((num,1))**(1/3)*1.10+o
    xx=a[np.linalg.norm(a-o,axis=1)<4.2]
    r=minimize(clear,q.ravel(),args=(xx,o),method='L-BFGS-B',jac=True,options={'maxiter':250,'ftol':1e-12})
    return r.x.reshape(-1,3),bool(r.success)
def trial(case,rep,dt=.004):
    tag,m,x,idx,ids3,kind,n,U,reused=case
    i=ids3[0];kn=cKDTree(x).query(x[i],13)[1]
    cut=np.flatnonzero(np.linalg.norm(x-x[i],axis=1)<=1.35)
    assert len(set(cut)&set(kn))==13
    a=np.delete(x,cut,axis=0)
    o=np.rint(x[i])
    p,conv=cloud(a,o,len(cut),[1231906,idx,rep%2])
    y=np.vstack([a,p]);dmin=cKDTree(y).query(y,2)[0][:,1].min()
    key=dict(tag=tag,match=idx,kind=kind,i=i+m,rep=rep,step=dt)
    info=dict(**key,budget=len(cut),distance=np.linalg.norm(o-x[i]),dmin=dmin,ok=int(conv))
    added=[dict(**key,no=h,x=r[0],y=r[1],z=r[2]) for h,r in enumerate(p)]
    if dmin<.84:F=[y];drift=np.nan
    else:
        v=random_v(y,[315918,idx,rep%2])*(-1 if rep>=2 else 1)
        F,_,th=run(y,v,dt=dt,blocks=10,save=1,alpha=0.)
        drift=max(abs(th[:,5]-th[0,4]))/len(y)
    out=[];near=np.where(np.linalg.norm(a-x[i],axis=1)<=3.5)[0]
    for k,f in enumerate(F):
        R,b=fit(a,f[:len(a)]);Y=f@R+b
        t=check(x,i,Y,len(a),n,U)
        j=t['index']+len(a)
        R2,b2=fit(a[near],f[near])
        local_error=np.linalg.norm(f[j]@R2+b2-x[i])
        ns=cKDTree(Y).query(Y[j],13)[1][1:]
        dm=cdist(x[cut],Y[len(a):])
        u,h=linear_sum_assignment(dm)
        err=dm[u,h]
        out.append(dict(**info,frame=k,drift=drift,max_err=max(err),nclose=sum(err<=.30),local_error=local_error,new_neighbors=int(sum(ns>=len(a))),**t))
    return out,added
def series(name='gas',dt=.004,reps=(0,1,2)):
    results=[];points=[]
    for c in cases():
        for rep in reps:
            a,b=trial(c,rep,dt)
            results.extend(a);points.extend(b)
        print(name,c[0],c[3],c[5],len(results),flush=True)
        write(name,results);write(name+'_new',points)
if __name__=='__main__':series()

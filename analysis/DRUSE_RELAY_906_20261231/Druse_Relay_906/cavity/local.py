from fill import *
from scipy.spatial.transform import Rotation
from grains import _polar
from md import run
def allcost(q,x,o):
    y=q.reshape(-1,3);m=len(y)
    d=y[:,None]-np.concatenate((y,x))[None]
    r2=np.sum(d*d,axis=2)
    i,j=np.where((r2<rc*rc)&(np.arange(m)[:,None]<np.arange(len(x)+m)))
    r=np.sqrt(np.maximum(r2[i,j],1.e-14))
    a=1/r**6
    h=((24*a*(1-2*a)/r-du)/r)[:,None]*d[i,j]
    grad=np.zeros_like(y)
    np.add.at(grad,i,h)
    b=j<m
    np.add.at(grad,j[b],-h[b])
    dr=y-o;R=np.linalg.norm(dr,axis=1)
    ex=np.maximum(0,R-2.1)
    return pot(r).sum()+100*ex@ex,(grad+200*ex[:,None]*dr/np.maximum(R[:,None],1e-12)).ravel()
def rebuild(a,o,count,G):
    xx=a[np.linalg.norm(a-o,axis=1)<4.8]
    grid=np.indices((25,)*3).reshape(3,-1).T*.18-2.16
    g=grid[np.linalg.norm(grid,axis=1)<=2.1]@G.T+o
    p=g[cKDTree(xx).query(g)[0]>.9];E=pot(cdist(p,xx)).sum(1)
    yy=[]
    for i in range(count):
        if not len(p):break
        j=np.argmin(E)
        r=minimize(allcost,p[j],args=(np.vstack([xx]+yy),o),method='L-BFGS-B',jac=True,options={'maxiter':60,'ftol':1.e-11})
        q=r.x;yy.append(q)
        h=np.linalg.norm(p-q,axis=1)
        use=h>.90;p=p[use];E=E[use]+pot(h[use])
    if not yy:return np.empty((0,3)),0.,0.,False
    p=np.array(yy)
    r=minimize(allcost,p.ravel(),args=(xx,o),method='L-BFGS-B',jac=True,options={'maxiter':240,'ftol':1.e-12})
    return r.x.reshape(-1,3),r.fun,np.linalg.norm(r.jac),r.success
def random_v(x,seed):
    v=np.random.default_rng(seed).normal(size=x.shape)
    z=x-x.mean(0);v-=v.mean(0)
    Q=z.T@z;v-=np.cross(np.linalg.solve(np.trace(Q)*np.eye(3)-Q,np.cross(z,v).sum(0)),z)
    return v*np.sqrt(.055*(3*len(x)-3)/(v*v).sum())
def fit(a,f):
    R=_polar((f-f.mean(0)).T@(a-a.mean(0)))
    return R,a.mean(0)-f.mean(0)@R
def localcase(case,orient,dt=.004):
    tag,m,x,idx,ids3,kind,n,U,reused=case
    i=ids3[0];kn=cKDTree(x).query(x[i],13)[1]
    cut=np.flatnonzero(np.linalg.norm(x-x[i],axis=1)<=1.35)
    a=np.delete(x,cut,axis=0)
    G=Rotation.from_rotvec(np.array([1.,2.,3.])*.71*orient/np.sqrt(14)).as_matrix()
    o=np.rint(x[i]@G)@G.T
    p,e,grad,conv=rebuild(a,o,len(cut),G)
    y=np.vstack([a,p]);dmin=cKDTree(y).query(y,2)[0][:,1].min()
    key=dict(tag=tag,match=idx,kind=kind,i=i+m,orient=orient,step=dt)
    cover=len(set(kn)&set(cut))
    info=dict(**key,budget=len(cut),old13_removed=cover,added=len(p),distance=np.linalg.norm(o-x[i]),dmin=dmin,energy=e,grad=grad,ok=int(conv))
    added=[dict(**key,no=h,x=r[0],y=r[1],z=r[2]) for h,r in enumerate(p)]
    if dmin<.8 or len(p)!=len(cut):
        F=[y];drift=np.nan
    else:
        v=random_v(y,[315906,idx,orient])
        F,_,th=run(y,v,dt=dt,blocks=10,save=1,alpha=0.)
        drift=max(abs(th[:,5]-th[0,4]))/len(y)
    out=[]
    for k,f in enumerate(F):
        R,b=fit(a,f[:len(a)]);Y=f@R+b
        t=check(x,i,Y,len(a),n,U)
        dm=cdist(x[cut],Y[len(a):])
        u,h=linear_sum_assignment(dm)
        err=dm[u,h] if len(h)==len(cut) else np.array([np.inf])
        out.append(dict(**info,frame=k,drift=drift,max_err=max(err),nclose=sum(err<=.30),**t))
    return out,added
def main(dt=.004,name='local'):
    results=[];points=[]
    for c in cases():
        for j in (0,1):
            a,b=localcase(c,j,dt)
            results.extend(a);points.extend(b)
        print(c[0],c[3],c[5],len(results),flush=True)
        write(name,results);write(name+'_new',points)
if __name__=='__main__':main()

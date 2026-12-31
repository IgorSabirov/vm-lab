import numpy as np
from scipy.spatial import cKDTree,Delaunay
from scipy.optimize import minimize
from scipy.spatial.distance import cdist
from scipy.optimize import linear_sum_assignment
from pathlib import Path
from collections import defaultdict
import csv,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'seam'))
from relay import motifs,angle,_local
OUT=Path('out')
def write(name,rr):
    with open(OUT/(name+'.csv'),'w') as f:
        w=csv.DictWriter(f,fieldnames=rr[0]);w.writeheader();w.writerows(rr)
def ids(ix):return ' '.join(map(str,ix))
rc=2.30; uc=4*(rc**-12-rc**-6);du=24*(rc**-7-2*rc**-13)
def pot(r):
    a=np.maximum(r,1e-7)**-6
    return np.where(r<rc,4*a*(a-1)-uc-(r-rc)*du,0.)
def cost(q,x):
    d=q-x;r2=np.sum(d*d,axis=1);s=r2<rc*rc
    r=np.maximum(np.sqrt(r2[s]),1.e-7);k=r**-6
    return np.sum(pot(r)),((24*k*(1-2*k)/r-du)/r)@d[s]
def insert(x):
    tet=Delaunay(x).simplices
    p=x[tet[:,0]];A=x[tet[:,1:]]-p[:,None]
    ok=abs(np.linalg.det(A))>1e-9
    p=p[ok];A=A[ok]
    h=np.linalg.solve(2*A,np.sum(A*A,axis=2,keepdims=True))[:,:,0]
    r2=(h*h).sum(1);u=(r2>=.94**2)&(r2<=rc**2)
    trial=(p+h)[u]
    if not len(trial):return None,{}
    E=np.sum(pot(cdist(trial,x)),axis=1)
    i=E.argmin();q=trial[i]
    other=np.linalg.norm(trial-q,axis=1)>.6
    v=min(E[other],default=np.nan)
    m=minimize(cost,q,args=(x,),method='L-BFGS-B',jac=True,options=dict(maxiter=100,gtol=1.e-8,ftol=1.e-13))
    y=m.x if m.fun<=E[i] else q
    return y,dict(count=len(trial),raw=E[i],runnerup=v,gap=v-E[i],relaxed=cost(y,x)[0],grad=np.linalg.norm(cost(y,x)[1]),ok=int(m.success),dx=np.linalg.norm(y-q),x=y[0],y=y[1],z=y[2])
def backfill(x,budget):
    logs=[]
    for j in range(budget):
        y,info=insert(x)
        if y is None:break
        x=np.vstack([x,y])
        logs.append(dict(order=j,**info))
    return x,logs
def cases():
    group=defaultdict(lambda:defaultdict(list))
    for r in csv.DictReader(open('../seam/out/persistence.csv')):
        if r['mode']=='removed' and r['step']=='0.001':
            group[r['tag']][int(r['c'])].append((int(r['a']),int(r['b'])))
    for tag in sorted(group):
        w=np.load('../seam/in/'+tag+'.npz')
        m=len(w['x']);y=w['y']
        d=cKDTree(y[:m]).query(y[m:])[0]
        x=y[m:];tree=cKDTree(x)
        cls=_local(x,tree,.15,1.35)[0];K,N,U=motifs(x)
        fc=np.flatnonzero((cls==1)&(d>rc));taken=set()
        for idx in sorted(group[tag]):
            orig=np.array([idx,*min(group[tag][idx])])-m
            t=np.where(np.all(K==orig,axis=1))[0].item()
            yield tag,m,x,idx,orig,'twin',N[t],U[t],0
            if not len(fc):continue
            i=min(fc,key=lambda i:(int(i) in taken,np.linalg.norm(x[i]-x[orig[0]]),i))
            nb=tree.query(x[i],13)[1][1:]
            a,b=np.triu_indices(len(nb),k=1)
            tgt=np.sort(np.linalg.norm(x[orig[1:]]-x[orig[0]],axis=1))
            cost0=abs(np.linalg.norm(x[nb[a]]-x[nb[b]],axis=1)-np.linalg.norm(x[orig[1]]-x[orig[2]]))
            q=np.linalg.norm(x[nb]-x[i],axis=1)
            c0=cost0+abs(np.minimum(q[a],q[b])-tgt[0])+abs(np.maximum(q[a],q[b])-tgt[1])
            j=np.argmin(c0+10*(cls[nb[a]]!=1)+10*(cls[nb[b]]!=1))
            yield tag,m,x,idx,np.array([i,nb[a[j]],nb[b[j]]]),'fcc',N[t],U[t],int(i in taken)
            taken.add(i)
def check(x,i,y,end,n,U):
    z=y[end:];stats={'site_error':np.nan,'class_id':0,'D':0,'oriented':0,'order_ok':0,'new3':0,'index':-1}
    if len(z)==0:return stats
    j=np.linalg.norm(z-x[i],axis=1).argmin()+end
    t=cKDTree(y)
    cls=_local(y,t,.15,1.35)[0]
    k,v,u=motifs(y,subset=[j])
    ok=ordok=0;new=0
    for a,b,c in zip(k,v,u):
        d=b@n
        if abs(d)>=np.cos(np.deg2rad(12)):
            ok=1;c=c if d>=0 else c[::-1]
            if max(angle(c,U))<=12:
                ordok=1
                if min(a)>=end:new=1
    return dict(site_error=np.linalg.norm(y[j]-x[i]),class_id=int(cls[j]),D=int(len(k)>0),oriented=ok,order_ok=ordok,new3=new,index=int(j-end))
def calc(case):
    tag,m,x,idx,ids3,kind,n,U,reused=case
    i=ids3[0];kn=cKDTree(x).query(x[i],13)[1]
    ball=np.flatnonzero(np.linalg.norm(x-x[i],axis=1)<=1.35)
    rows=[];logs=[]
    for mode,cut in [('one',ids3[:1]),('three',ids3),('ball',ball)]:
        a=np.delete(x,cut,axis=0)
        y,info=backfill(a,len(cut))
        rid=dict(tag=tag,match=idx,kind=kind,i=i+m,mode=mode)
        for e in info:logs.append(dict(**rid,**e))
        pos=y[len(a):];d=cdist(x[cut],pos)
        if len(pos)==len(cut):
            r,c=linear_sum_assignment(d)
            err=d[r,c]
        else:err=np.full(len(cut),np.inf)
        k=check(x,i,y,len(a),n,U)
        rows.append(dict(**rid,repeat=reused,removed=ids(cut+m),budget=len(cut),old13_removed=len(set(kn)&set(cut)),added=len(pos),
                         max_err=max(err),mean_err=np.mean(err),recovered=sum(err<.30),**k))
    return rows,logs
if __name__=='__main__':
    allrows=[];alllogs=[]
    for case in cases():
        rr,ll=calc(case);allrows.extend(rr);alllogs.extend(ll)
        print(len(allrows),case[0],case[3],case[5],flush=True)
        write('decode',allrows);write('wells',alllogs)

from gas import *
def rigid(x,v):
    z=x-x.mean(0);q=z.T@z
    w=np.linalg.solve(q.trace()*np.eye(3)-q,np.cross(z,v).sum(0))
    return v.mean(0)+np.cross(w,z)
def series():
    from itertools import product
    tag,m,x,idx,ids3,kind,n,U,reused=next(c for c in cases() if c[0]=='3m010' and c[3]==1332 and c[5]=='twin')
    i=ids3[0];cut=np.flatnonzero(np.linalg.norm(x-x[i],axis=1)<=1.35)
    assert len(cut)==13
    a=np.delete(x,cut,axis=0);o=np.rint(x[i])
    p,_=cloud(a,o,len(cut),[1231906,idx,0]);y=np.vstack([a,p]);h=len(a)
    v=random_v(y,[315918,idx,0])
    r=np.vstack([rigid(a,v[:h]),rigid(p,v[h:])])
    rr=[];summary=[];data=dict(start=y,removed=x[cut],v=v,rigid=r)
    for dt in (.004,.002,.001):
        for sign in product([1,-1],repeat=3):
            outer,inner,joint=sign
            u=np.vstack([outer*(v-r)[:h],inner*(v-r)[h:]])+joint*r
            if outer==inner==joint:u=outer*v
            residual=max(abs((u*u).sum()-(v*v).sum()),np.linalg.norm(u.sum(0)),np.linalg.norm(np.cross(y,u).sum(0)))
            assert residual<1.e-8
            code=''.join('+' if t==1 else '-' for t in sign)
            F,V,th=run(y,u,dt=dt,blocks=30,save=1,alpha=0.)
            data[f'{dt}_{code}']=F[[0,10,20,30]]
            drift=max(abs(th[:,5]-th[0,4]))/len(y)
            counts=[]
            for k,f in enumerate(F):
                R,b=fit(a,f[:h]);Y=f@R+b
                t=check(x,i,Y,h,n,U)
                j=t['index']+h;ns=cKDTree(Y).query(Y[j],13)[1][1:]
                dm=cdist(x[cut],Y[h:]);l,g=linear_sum_assignment(dm)
                err=dm[l,g]
                hit=int(t['new3']==1 and min(ns)>=h and t['site_error']<=.3)
                counts.append(hit)
                rr.append(dict(dt=dt,signs=code,t=round(.24*k,2),hit=hit,maxerr=max(err),nclose=sum(err<=.3),new=int(sum(ns>=h)),**t))
            summary.append(dict(dt=dt,signs=code,at24=counts[10],at48=counts[20],at72=counts[30],total=sum(counts),series=''.join(map(str,counts)),drift=drift,residual=residual))
            print(summary[-1],flush=True)
            write('split',rr);write('split_summary',summary)
        np.savez_compressed(OUT/'split.npz',**data)
if __name__=='__main__':series()

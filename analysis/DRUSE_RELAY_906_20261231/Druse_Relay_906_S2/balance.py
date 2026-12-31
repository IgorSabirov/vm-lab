"""Per-block donor energy, counter of broken initial links and global residual."""
from run import *
from dry import conditions
from validate_raw import static

def one(t):
    root,b,j,h,s=t
    x,v,m,n=initial(root,b,j,s)
    X,V,th=ex.run(x,v,dt=.004,save=1)
    with np.load(file(t)) as f:
        assert all(w.tobytes()==f[k].tobytes() for w,k in [(X[::25],'x'),(V[-1],'v'),(th,'th')])
    mask=quartet(root,b,s)[7]
    pairs=cKDTree(x[:m]).query_pairs(1.35,output_type='ndarray')
    i,k=pairs[mask[pairs].all(1)].T
    keep=np.mean(np.sum((X[:,i]-X[:,k])**2,axis=2)<=1.35**2,axis=1)
    target=V[1:].mean(axis=1,keepdims=True)
    before=target+(V[1:]-target)/th[:,1,None,None]
    dq=.5*np.sum((V[1:]**2-before**2),axis=-1)
    assert np.max(abs(dq.sum(1)-(th[:,6]-th[:,5])))<1e-8
    q=np.r_[0.,dq[:,:m].sum(1)]
    U=np.array([ex.energy(z[:m]) for z in X])
    K=.5*np.sum(V[:,:m]**2,axis=(1,2))
    E=K+U
    W=E-E[0]-np.cumsum(q)
    resid=np.r_[0.,np.cumsum(th[:,5]-th[:,4])]
    temp=np.sum((V[:,:m]-V[:,:m].mean(axis=1,keepdims=True))**2,axis=(1,2))/(3*m-3)
    temp_g=np.sum((V[:,m:]-V[:,m:].mean(axis=1,keepdims=True))**2,axis=(1,2))/(3*1450-3)
    etot=np.r_[th[0,4],th[:,6]]
    assert max(abs(static(X[p],V[p])-etot[p]) for p in range(0,251,25))<1e-8
    assert np.max(abs(etot-etot[0]-np.r_[0.,np.cumsum(dq.sum(1))]-resid))<1e-8
    key=dict(root=root,b=b,j=j,setting=s,m=m)
    records=[dict(**key,block=p,t=round(.24*p,2),K=K[p],U=U[p],Q=q[p],W=W[p],
                 T=temp[p],Tg=temp_g[p],core_keep=keep[p],total_residual=resid[p]) for p in range(251)]
    ix=np.flatnonzero(keep<.9)
    hit=int(ix[0]) if len(ix) else None
    r=dict(**key,time90=round(.24*hit,2) if hit else '',peakT=max(temp[1:]),time_peak=round(.24*(temp[1:].argmax()+1),2),
           finalT=temp[-1],heat_per=q.sum()/m,work_per=W[-1]/m,dE_per=(E[-1]-E[0])/m,
           residual_max=max(abs(resid)),abs_drift_budget=np.sum(abs(th[:,5]-th[:,4])),
           final_core=keep[-1],path_hash=digest(X,V,th))
    return r,records
if __name__=='__main__':
    tasks=[t for t in conditions() if t[2] in [0,3]]
    data=[]
    with ProcessPoolExecutor(min(int(os.environ.get('WORKERS','2')),4)) as p:
        for i,v in enumerate(p.map(one,tasks),1):
            data.append(v)
            if i%6==0:print('Energy replay',i,flush=True)
    ex.savecsv(OUT/'results'/'energy.csv',[a for a,r in data])
    ex.savecsv(OUT/'results'/'energy_path.csv',[line for a,r in data for line in r])
    for s in ['CS','CM','CL']:
        q=[a for a,r in data if a['setting']==s]
        print(s,len(q),sum(a['time90']!='' for a in q),*[np.mean([a[k] for a in q]) for k in ('peakT','heat_per','work_per','dE_per')],flush=True)

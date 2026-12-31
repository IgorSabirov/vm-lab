from inspect_graph import *
from numpy.linalg import norm
def shell(x,ii,ref=None):
    m=cKDTree(x).query(x[ii],k=14)
    jj=m[1][:,1:13]
    if ref is not None: assert np.array_equal(np.sort(jj,axis=1),np.sort(ref,axis=1))
    return jj,np.min(m[0][:,13]-m[0][:,12])
def terminal(x,ii=G[3:],ref=None):
    jj,d=shell(x,ii,ref)
    u=x[jj]-x[ii,None]
    c,mt,gap=order(u)
    z=(u*u).sum((1,2))/12
    du=2*(u+u[np.arange(len(ii))[:,None],mt]-u*c[:,None,None]/12)/(z[:,None,None]*len(ii))
    da=np.zeros_like(x)
    np.add.at(da,jj,du)
    np.add.at(da,ii,-du.sum(1))
    assert norm(da.sum(0))<1e-10 and abs((x*da).sum())<1e-10
    return c.mean(),da,gap.min(),d
def adjoint(X,th,first,last,samples,p,mask):
    n=len(X[0]);take=np.zeros(last+1,np.int32);take[samples]=1
    pts=np.flatnonzero(take)[::-1];assert pts.min()>=first and pts.max()<last
    P=np.stack([p]*3);V=np.zeros_like(P);val=np.empty((len(pts),)+P.shape)
    test=np.zeros(2)
    i,v=ct.c_int,ct.c_void_p
    r=lib().reverse_lj;r.argtypes=[i]*4+[v]*8;r.restype=i
    arrays=[X,th,mask,P,V,take,val,test]
    assert all(z.flags.c_contiguous for z in arrays) and X.dtype==P.dtype==th.dtype==np.float64 and mask.dtype==np.int32
    assert r(n,3,first,last,*[z.ctypes.data for z in arrays])==len(pts)
    assert test[0]>1e-14 and test[1]<1e-11 and np.isfinite(val).all()
    return dict(zip(pts,val)),test
def forward(x0,v0,th,lo,hi,frozen):
    x,v=x0.copy(),v0.copy()
    r=lib().forward_lj
    r.argtypes=[ct.c_int]*3+[ct.c_void_p]*3+[ct.c_int]
    r.restype=ct.c_int
    assert not r(len(x),lo,hi,x.ctypes.data,v.ctypes.data,th.ctypes.data,frozen)
    return x
def velocity(X,i):
    # v_i after possible thermostat, using the following drift.
    x=X[i];a,b=cKDTree(x).query_pairs(2.30,output_type='ndarray').T
    u=x[a]-x[b];r=norm(u,axis=1);l=r**-6;c=2.3
    g=24*l*(2*l-1)/r**2+24*c**-7*(1-2*c**-6)/r
    F=np.zeros_like(x);np.add.at(F,a,g[:,None]*u);np.add.at(F,b,-g[:,None]*u)
    return (X[i+1]-x)/L-F*L*.5
def basis(x,v,ids):
    a=x[ids]-x[ids].mean(0)
    b=np.stack([np.tile(e,(len(ids),1)) for e in np.eye(3)]+[np.cross(e,a) for e in np.eye(3)]+[v[ids]])
    rows=b.reshape(len(b),-1)
    Q,r=np.linalg.qr(rows.T)
    assert np.abs(np.diag(r)).min()>1e-9
    return Q
def projected(z,ids,Q):
    a=z[ids].ravel()
    return (a-Q@(Q.T@a)).reshape(-1,3)
def check(h,X,th,nbr,mask):
    rows=[]
    # One intervening thermostat, with enough steps for indirect transfer by forces.
    first,last=B-240,B
    x=X[first];v=velocity(X,first)
    ids=support(nbr[first])[0];Q=basis(x,v,ids)
    _,p,_,_=terminal(X[last])
    zz,_=adjoint(X,th,first,last,[first],p,mask)
    for mode in (0,1):
        g=projected(zz[first][mode],ids,Q)
        u=np.zeros_like(v);u[ids]=g/norm(g)
        assert abs(np.sum(v*u))<1.e-12 and norm(u.sum(0))<1.e-12 and norm(np.cross(x,u).sum(0))<1.e-12
        dx=norm((forward(x,v,th,first,last,mode)-X[last]).ravel(),np.inf)
        errs=[]
        for e in (.00064,.00032,.00016,.00008,.00004,.00002,.00001):
            pair=[terminal(forward(x,v+j*e*u,th,first,last,mode),ref=nbr[last,3:])[0] for j in (-1,1)]
            d=(pair[1]-pair[0])/(2*e);err=abs(d/norm(g)-1)
            rows.append(dict(h=h,mode=mode,a=first,b=last,eps=e,derivative=norm(g),finite=d,error=err,maxrestart=dx));errs.append(err)
        print('finite',h,mode,dx,norm(g),errs,flush=True)
        assert sum(max(a,b)<1e-3 for a,b in zip(errs,errs[1:]))>=1
    return rows
def calculate(h):
    X,nbr,_=get(h);th=np.ascontiguousarray(np.load(I/f'H{h}.npz')['th'])
    a,b=support(nbr[A])[0],support(nbr[B])[1]
    x=X[A];mask=np.int32(cdist(x,x[G[:3]]).min(1)<cdist(x,x[G[3:]]).min(1))
    mask[a]=1;mask[b]=0
    assert not len(np.intersect1d(a,b))
    checks=check(h,X,th,nbr,mask)
    C,p,gap,margin=terminal(X[B],ref=nbr[B,3:])
    print('destination',h,C,gap,margin,flush=True)
    pts=[A,1854,2405,2653,3600,3926,4800,6000,6247,6709,7200,B-240,B-120,B-60,B-10,B-5,B-4,B-3,B-2,B-1]
    fields,test=adjoint(X,th,A,B,pts,p,mask)
    rows=[];matched=[];controls=[];samples={}
    for i,z in fields.items():
        x=X[i];v=velocity(X,i)
        zones={'As':a,'Ac':G[:3],'Bs':b,'Bc':G[3:]}
        for label,ids in zones.items():
            Q=basis(x,v,ids);r=np.stack([projected(q,ids,Q) for q in z])
            w=norm(r,axis=(1,2))
            rows.append(dict(h=h,i=i,scope=label,n=len(ids),active=w[0],frozen=w[1],cut=w[2],
              frozen_vs_active=norm(r[1]-r[0])/w[0] if w[0] else '',cosine=np.sum(r[0]*r[1])/(w[0]*w[1]) if np.all(w[:2]) else '',
              global_frozen_share=w[1]**2/(norm(z[1])**2),score=C,gap=gap,shell_margin=margin,thermostat_error=test[1],min_cut2gap=test[0]))
            if label.startswith('A'):assert w[2]==0
            if label=='As' and i==A:ref=w
        if i==A:
            tree=cKDTree(x);T=tree.query(x,k=len(a))[1]
            dist=norm(x-x[G[3:]].mean(0),axis=1);ideal=dist[a].mean()
            # Same cardinality, no atom shared with either comparison group; nearest 50 to mean radius.
            idx=np.flatnonzero(~np.isin(T,np.r_[a,b]).any(1))
            chosen=idx[np.argsort(np.abs(dist[T[idx]].mean(1)-ideal))[:50]]
            for j in chosen:
                ids=T[j];Q=basis(x,v,ids)
                w=np.array([norm(projected(q,ids,Q)) for q in z])
                controls.append(dict(h=h,center=j+512,d=dist[ids].mean(),goal=ideal,active=w[0],frozen=w[1],ref_active=ref[0],ref_frozen=ref[1]))
            for name,col in [('active',0),('frozen',1)]:
                u=[q[name] for q in controls]
                matched.append(dict(h=h,mode=name,n=len(u),ref=ref[col],median=np.median(u),min=min(u),max=max(u),above=sum(w>ref[col] for w in u)))
            samples.update(gradient=z,source=a+512,target=b+512,mask=mask)
    np.savez_compressed(O/f'adjoint{h}.npz',**samples)
    print('matched',matched,flush=True)
    return rows,checks,controls,matched
if __name__=='__main__':
    build()
    for name,(a,b) in zip(['sensitivities','finite','controls','matched'],zip(calculate(8),calculate(9))):write(name,a+b)

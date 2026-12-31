"""Continuous-distance guards and first nonzero term of a localized response."""
from sensitivity import *
from scipy.sparse import bsr_matrix,csr_matrix
def guard(h,X,nbr):
    # For a point in a drift between i and i+1 use its nearest frame k.
    # Each pair distance differs by <= max_atom_step from that at k.
    # The 12th order statistic is Lipschitz in the same norm.
    # All potential neighbors then lie within d12 + 2*max_atom_step.
    Y=X[A:B+1]
    jump=max(norm(x-y,axis=1).max() for x,y in zip(Y,Y[1:]))
    result=[]
    for k,x in enumerate(Y):
        d=cdist(x[G],x)
        radii=d[np.arange(6),nbr[k+A,:,11]]
        assert (np.partition(d,12,axis=1)[:,12]==radii).all() or np.max(abs(np.partition(d,12,axis=1)[:,12]-radii))<1.e-13
        cand=d <= radii[:,None]+2*jump+1.e-10
        a,b=[np.flatnonzero(r.any(0)) for r in (cand[:3],cand[3:])]
        tab=cdist(x[a],x[b]);i,j=np.unravel_index(tab.argmin(),tab.shape)
        result.append(dict(h=h,i=k+A,maxjump=jump,atom_a=a[i]+512,atom_b=b[j]+512,nA=len(a),nB=len(b),d=tab[i,j],bound=tab[i,j]-jump-1e-10))
    row=min(result,key=lambda z:z['bound']);print('guard',row,flush=True)
    assert row['bound']>2.30
    return row
def offdiagonal(x):
    # Independent matrix version of derivatives, returning off-diagonal blocks only.
    i,j=cKDTree(x).query_pairs(2.3,output_type='ndarray').T
    i,j=np.r_[i,j],np.r_[j,i];r=x[i]-x[j];d=norm(r,axis=1);u=r/d[:,None]
    k=24*(2*d**-13-d**-7+2.3**-7-2*2.3**-13)
    w=24*(-26*d**-14+7*d**-8)
    forcegrad=(k/d)[:,None,None]*np.eye(3)+((w-k/d)[:,None,None]*u[:,:,None]*u[:,None,:])
    idx=np.lexsort((j,i));counts=np.bincount(i,minlength=len(x))
    ptr=np.r_[0,np.cumsum(counts)]
    return bsr_matrix((-forcegrad[idx],j[idx],ptr),shape=(3*len(x),)*2),csr_matrix((np.ones_like(i),(i,j)),shape=(len(x),)*2)
def leading(h,X):
    x=X[A];v=velocity(X,A)
    P=np.zeros((3*len(x),9))
    a=(3*G[:3,None]+np.arange(3)).ravel();b=(3*G[3:,None]+np.arange(3)).ravel()
    P[a,:]=np.eye(9);Q=basis(x,v,G[:3])
    P=P@(np.eye(9)-Q@Q.T)
    paths=np.zeros(len(x),np.int64);paths[G[:3]]=1
    out=[]
    for s in range(1,5):
        Y=P[b].reshape(3,3,9)*(L**(2*s-1))
        for j in range(3):
            out.append(dict(h=h,drifts=s,center=G[3+j]+512,walks=paths[G[3+j]],value=norm(Y[j]),maximum=np.linalg.svd(Y[j],compute_uv=False)[0]))
            if s<=3:assert paths[G[3+j]]==0 and not Y[j].any()
            if s==4:assert paths[G[3+j]]>0 and norm(Y[j])>0
        if s!=4:
            J,E=offdiagonal(X[A+s]);P=J@P;paths=E@paths
        else:
            # Compare each directional derivative against reverse-mode integration.
            th=np.ascontiguousarray(np.load(I/f'H{h}.npz')['th']);ref=np.zeros((9,9));mask=np.zeros(len(x),np.int32)
            for j,idx in enumerate(b):
                p=np.zeros_like(x);p.flat[idx]=1.
                z,_=adjoint(X,th,A,A+s,[A],p,mask)
                ref[j]=projected(z[A][1],G[:3],Q).ravel()
            rel=norm(ref-Y.reshape(9,9))/norm(ref);assert rel<1e-10
            for row in out:row['relcheck']=rel
    print('first derivative',out[-3:],flush=True)
    return out
if __name__=='__main__':
    r=[];s=[]
    for h in (8,9):
        X,nbr,_=get(h);r.append(guard(h,X,nbr));s+=leading(h,X)
    write('bounds',r);write('onset',s)

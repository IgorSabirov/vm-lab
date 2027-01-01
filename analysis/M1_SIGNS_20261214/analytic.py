"""Second computation. Reduce PV integrals by Gaussian integration by parts. Only a 1D correlation integral remains."""
from core import *
from scipy.special import roots_legendre
def comb(m):return list(it.combinations(range(m),2))
@lru_cache(None)
def leg(n):
    x,w=roots_legendre(n)
    # r=1-((1-x)/2)^2, improves the endpoint near |rho|=1
    return (1-((1-x)/2)**2),w*(1-x)/2
def basepv(S,npts):
    h=len(S)
    if h==0:return 1.
    if h==2:return -np.arcsin(np.clip(S[0,1]/np.sqrt(S[0,0]*S[1,1]),-1.,1.))
    assert h==4
    # Normalized 4D PV integral equals (pi/2)^2 E product(sign Gaussian).
    H=S/np.sqrt(np.outer(S.diagonal(),S.diagonal()))
    s,w=leg(npts)
    z=0.
    for i,j in comb(4):
        k,l=sorted({0,1,2,3}-{i,j})
        rho=s*H[i,j];dd=(1-rho*rho)
        u,v=s*H[i,k],s*H[j,k];a,b=s*H[i,l],s*H[j,l]
        cr=s*H[k,l]-(u*a+v*b-rho*(u*b+v*a))/dd
        r=cr/np.sqrt((1-(u*u+v*v-2*rho*u*v)/dd)*(1-(a*a+b*b-2*rho*a*b)/dd))
        z+=H[i,j]*(w@(np.arcsin(np.clip(r,-1.,1.))/np.sqrt(dd)))
    return z
@lru_cache(None)
def arrays(m):
    ids=np.indices((m,)*6).reshape(6,-1)
    s=np.sum(7**ids,axis=0)
    val,index=np.unique(s,return_inverse=True)
    counts=[tuple(map(int,((v//(7**np.arange(m)))%7))) for v in val]
    return ids,index,counts
def moments(R,npts):
    m=len(R)
    @lru_cache(None)
    def groups(active):
        A=[i for i in range(m) if active>>i&1]
        B=[i for i in range(m) if not active>>i&1]
        G=R[np.ix_(A,A)];J=np.linalg.inv(G)
        F=R[np.ix_(A,B)]; P=J@F
        # boundary case for k_i all 1 on A, zero on B.
        I=0.
        if len(A)%2==0:
            S=R[np.ix_(B,B)]-F.T@P
            I=basepv(S,npts)/np.sqrt(np.linalg.det(G))
        return A,B,J,P,I
    @lru_cache(None)
    def integral(k):
        mask=sum(1<<i for i,r in enumerate(k) if r)
        A,B,J,P,I=groups(mask)
        if max(k)==1:return I
        ix=next(i for i,r in enumerate(k) if r>1)
        p=A.index(ix); remaining=list(k);remaining[ix]-=1
        val=0.
        for l,i in enumerate(A):
            coef=remaining[i]-1
            if coef:
                remaining[i]-=1;val+=J[p,l]*coef*integral(tuple(remaining));remaining[i]+=1
        for l,i in enumerate(B):
            remaining[i]=1;val-=P[p,l]*integral(tuple(remaining));remaining[i]=0
        return val
    z=np.array([integral(k) for k in arrays(m)[2]])
    groups.cache_clear();integral.cache_clear()
    return z
def integralD(C,R,npts=18):
    m=len(C);ids,index,_=arrays(m)
    I=moments(R,npts)
    result=[]
    for u in us:
        z=np.ones(ids.shape[1],dtype=complex)
        for j,col in enumerate(np.flatnonzero(u)):
            w=C[ids[j],col]
            z*=w.conj() if u[col]>0 else w
        result.append(2*(-2/np.pi)**(m//2)*(np.bincount(index,weights=z.imag)@I))
    return result
def pair_exact(C,rho,u):
    # Direct 2D analytic expression for a product of six linear forms.
    d=1-rho*rho;v=rho/np.sqrt(d)
    a=-15*v-10*v**3-3*v**5
    b,c,e=3/d**2.5,-3*rho/d**2.5,(1+2*rho*rho)/d**2.5
    z=np.array([1.+0j])
    for col in np.flatnonzero(u):
        f=C[:,col]
        z=np.convolve(z,f.conj() if u[col]>0 else f)
    return (-4/np.pi)*(z.imag@np.array([a,b,c,e,c,b,a]))
def delta(C,R,npts):
    F=np.zeros((2,128));err=0
    for h in indices:
        s=sets[h];r=R[np.ix_(s,s)]
        F[:,h]=integralD(C[s],r,npts)
        if len(s)==2:
            for j,u in enumerate(us):
                err=max(err,abs(F[j,h]-pair_exact(C[s],r[0,1],u)))
    return F,err
def run():
    gh8=np.load(out/'gh.npz')
    dat={};checks=[]
    for k in allkeys:
        for T in [0.,1.e-9,300.]:
            C,R,_=at(k,T);F,e=delta(C,R,24 if T==0 else 48)
            dat[k+'K'+str(T)]=F
            if T==0:
                check=gh8[k+'_8'][:,:,1];test='GH8'
            else:
                check,_=delta(C,R,28);test='GL28'
            for m in [2,4,6]:
                sel=sizes==m;err=np.max(abs(F[:,sel]-check[:,sel]))
                scale=np.max(abs(F[:,sel]))
                checks.append(dict(t=k,T=T,m=m,against=test,err=err,scale=scale,rel=err/max(scale,1e-290),err2=e))
            if T==0:assert abs(F-check).max()<1.e-11
        print('done',k,flush=True)
    save(checks,'recurrence_check')
    np.savez(out/'recurrence.npz',**dat)
    print(pd.DataFrame(checks).groupby(['T','m'])[['err','scale','rel','err2']].max().to_string())
if __name__=='__main__':run()

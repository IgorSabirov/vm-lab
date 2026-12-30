"""Full spin/shape/vector mode dynamics. Galerkin radius = distance in spin+shape graph plus oscillator number.
The leakage test includes couplings to the first omitted shell.
"""
from move import *
from scipy.sparse.csgraph import breadth_first_order
from scipy.sparse import csr_matrix,coo_matrix
from math import comb
def prepare(kind):
    X,E=graph(kind);H=ham(E);n=len(X)
    idx=np.flatnonzero(source(['0+'],X))
    # BFS using the two sources in the spin x shape graph
    dist=np.full(H.shape[0],10000,int);dist[idx]=0;q=idx
    for k in range(1,25):
        q=np.unique(H[q].indices);q=q[dist[q]>k];dist[q]=k
    return X,H,dist
def assemble(r,X,H,d):
    # block of oscillators of total number <=r-d per spin x shape basis ket
    n=len(X);used=np.flatnonzero(d<=r);L=d[used];f=shell(r)
    num=np.array([comb(r-i+3,3)for i in range(r+1)])[L]
    base=np.r_[0,np.cumsum(num)];N=base[-1]
    which=np.repeat(np.arange(len(used)),num)
    spin=used[which]//n;sh=used[which]%n;mode=np.arange(N)-base[which]
    H0=H[used][:,used].tocoo()
    rows=[];cols=[];coeff=[]
    def add(i,j,v):
        rows.append(i.astype(np.int32));cols.append(j.astype(np.int32));coeff.append(v)
    k=H0.row<H0.col;i,j=H0.row[k],H0.col[k];count=np.minimum(num[i],num[j]);m=np.repeat(np.arange(len(i)),count)
    w=np.arange(len(m))-np.repeat(np.r_[0,np.cumsum(count)[:-1]],count)
    add(base[i[m]]+w,base[j[m]]+w,H0.data[k][m])
    Xc=X-X.mean(1,keepdims=True);q=.5*np.einsum('ij,ijk->ik',occ[used//n],Xc[used%n])
    ids={tuple(x):i for i,x in enumerate(f)}
    for j in range(3):
        lower=np.array([ids.get(tuple(x),-1)for x in f-np.eye(3,dtype=int)[j]])
        b=np.flatnonzero((f[mode,j]>0)&(abs(q[which,j])>1.e-14))
        add(b,base[which[b]]+lower[mode[b]],np.sqrt(f[mode[b],j])*q[which[b],j])
    A=coo_matrix((np.concatenate(coeff),(np.concatenate(rows),np.concatenate(cols))),shape=(N,N)).tocsr()
    A=A+A.T+diags(f.sum(1)[mode].astype(float))
    rad=L[which]+f.sum(1)[mode]
    start=(mode==0)&(sh==0)
    V=np.zeros((N,2))
    V[start]=states(['0+','0-'])[spin[start]]
    return A,rad,spin,sh,mode,V
def one(kind,r,out,prepared):
    X,H,d=prepared
    A,rad,spin,sh,mode,V=assemble(r+1,X,H,d)
    inner=np.flatnonzero(rad<=r);outer=np.flatnonzero(rad==r+1)
    A0=A[inner][:,inner];B=A[outer][:,inner]
    spin=spin[inner];sh=sh[inner];mode=mode[inner]
    del A
    full=np.linalg.matrix_rank(X)==3
    M=A0-3*eye(len(inner))
    ts=np.array([.125,.25,.5,.75,1.])
    _,column=np.unique(sh*(mode.max()+1)+mode,return_inverse=True)
    def correlations(y):
        Z=np.zeros((35,column.max()+1),complex);Z[spin,column]=y
        G=den(Z);del Z
        S=ent(eigvalsh(G));TC=sum(binary(x)for x in G.diagonal().real@occ)-S
        return S,TC
    def statesums(Y,k):
        a=abs(Y)**2
        return np.array([a[sh>0].sum(),a[full[sh]].sum(),a[mode>0].sum(),a[spin==index([0,2,4])].sum(),a.sum()])
    stats=[]
    print(kind,'r',r,A0.shape,A0.nnz,flush=True)
    for k in range(2):
        w=V[inner,k]
        assert abs(w@w-1)<1.e-14
        # Polynomial exp(-it(H-3I)). Bound the time integral of the residual at order 60.
        Y=[w.astype(complex) for t in ts];err=np.zeros(len(ts));maxterm=1.
        leakage=[]
        for l in range(1,61):
            if l>=r+1:
                leak=B@w
                leakage.append(leak)
                err+=np.linalg.norm(leak)*ts**l/l
            w=(M@w)/l
            maxterm=max(maxterm,np.linalg.norm(w))
            for j,t in enumerate(ts):Y[j]+=(-1j*t)**l*w
        leakage.append(B@w)
        z=np.linalg.norm(M@w)
        err+=(z+np.linalg.norm(leakage[-1]))*ts**61/61
        # integral of squared polynomial boundary norm via 61-node Gauss rule.
        # Degree <=120. Avoid cancellation of pairs of huge Gram matrix entries.
        err2=(ts**61*z/61)**2
        nodes,weights=np.polynomial.legendre.leggauss(61)
        par=np.arange(r,61)
        Q=np.stack([((-.5j*t*(nodes+1))[:,None]**par[None,:]).T for t in ts])
        res=np.zeros((len(ts),len(nodes)))
        for start in range(0,len(leakage[0]),4096):
            Mz=np.stack([v[start:start+4096]for v in leakage],axis=1)
            # squared norm integral over [0,t] using the full polynomial.
            res+=np.square(Mz@Q.real).sum(1)
            res+=np.square(Mz@Q.imag).sum(1)
        err2=ts*np.sqrt(res@weights/2)+np.sqrt(err2)
        del leakage
        rec=[]
        for j,t in enumerate(ts):
            vals=statesums(Y[j],k)
            S,TC=correlations(Y[j])
            rec.append(dict(kind=kind,radius=r,dim=A0.shape[0],sign='+-'[k],t=t,Pchange=vals[0],P3=vals[1],Pfield=vals[2],P135=vals[3],normerr=abs(vals[4]-1),residual=err[j],error_quad=err2[j],S=S,Ispin_rest=2*S,TC=TC,peak=maxterm))
        stats+=rec
        print(k,'last',rec[-1],flush=True)
    return stats
if __name__=='__main__':
    out=Path(sys.argv[1]);rows=[]
    for kind in ['layer','fcc']:
        data=prepare(kind)
        for r in [11,15,18]:
            rows+=one(kind,r,out,data)
            write(out/'joint_time.csv',rows)

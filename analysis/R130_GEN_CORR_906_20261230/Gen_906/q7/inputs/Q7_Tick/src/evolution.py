from pathlib import Path
import sys,os,math,time,numpy as np
home=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(home/'base/src'))
from move import graph,shell,occ,words,states,hopping,ring
from scipy.sparse.csgraph import shortest_path
from scipy.sparse import coo_matrix,csr_matrix
from scipy.linalg import eigh_tridiagonal
from math import comb
from threadpoolctl import threadpool_limits

def build(R,a,meta=False):
    X,E=graph('fcc')
    g=shortest_path(sum(E),indices=0,unweighted=True).astype(int)
    order=np.argsort(g,kind='stable')
    h=order[a*g[order]<=R+a]
    cap=R+a-a*g[h];n=np.array([comb(int(i)+3,3)for i in cap])
    begin=np.r_[0,np.cumsum(n)].astype('int32')
    vals=shell(R+a).astype('int32')
    geo=np.repeat(np.arange(len(h),dtype='int32'),n)
    mo=np.arange(len(geo),dtype='int32')-begin[geo]
    inside=(a*g[h[geo]]+vals[mo].sum(1)<=R)
    inv=np.empty(len(geo),'int32');d=int(inside.sum())
    inv[inside]=np.arange(d);inv[~inside]=np.arange((~inside).sum())+d
    m=int((~inside).sum());indices=mo[inside];layer=vals[indices].sum(1)
    outer=35*d
    def link(x,y):
        return np.where(x<d,x+d*y,outer+(x-d)+y*m).astype('int32')
    edges=[]
    for u in E:
        z=u[h][:,h].tocoo()
        sel=z.row<z.col
        b,c=z.row[sel],z.col[sel];l=np.minimum(n[b],n[c])
        offset=np.arange(l.sum())-np.repeat(np.cumsum(l)-l,l)
        p=inv[np.repeat(begin[b],l)+offset];q=inv[np.repeat(begin[c],l)+offset]
        w=(p<d)|(q<d);edges.append((p[w],q[w]))
    fdict={tuple(f):i for i,f in enumerate(vals)}
    fo=[]
    for j in range(3):
        up=np.array([fdict.get(tuple(f),-1)for f in vals+np.eye(3,dtype=int)[j]],int)
        q=inv[begin[geo[inside]]+up[indices]]
        fo.append((q,np.sqrt(1.+vals[indices,j])))
    coord=(X-X.mean(1,keepdims=True))[h]
    load=.5*np.einsum('ij,kjl->ikl',occ,coord)
    H0=hopping(ring)
    diagonal=layer.astype(float)
    rows=[];cols=[];data=[]
    def add(i,j,v):
        rows.append(i);cols.append(j)
        data.append(np.full(len(i),v) if np.isscalar(v) else v)
    idx=np.arange(d,dtype='int32')
    for i in range(35):
        b=idx+d*i
        for s in np.flatnonzero(H0[i]):
            if s>i:add(b,idx+d*s,1.)
        for k in np.flatnonzero(occ[i]):
            x,y=edges[k];add(link(x,i),link(y,i),.5)
        for j,(q,f) in enumerate(fo):
            v=load[i,geo[inside],j]*f
            nz=abs(v)>1e-12
            add(b[nz],link(q[nz],i),v[nz])
    row,col,val=np.concatenate(rows),np.concatenate(cols),np.concatenate(data)
    del rows,cols,data
    keep=(row<outer)&(col<outer)
    A=coo_matrix((val[keep],(row[keep],col[keep])),shape=(outer,outer)).tocsr()
    A=A+A.T
    A.setdiag(np.tile(diagonal,35));A.sort_indices()
    row,col,val=row[~keep],col[~keep],val[~keep]
    B=coo_matrix((val,(np.maximum(row,col)-outer,np.minimum(row,col))),shape=(m*35,outer)).tocsr()
    B=B[np.diff(B.indptr)>0]
    prep=states(['0+','0-'])
    v0=np.zeros((2,outer));v0[:,::d]=prep.T
    if meta:return A,B,v0,d,(indices,geo[inside],load,fo,layer)
    return A,B,v0,d

def lanczos(A,B,v,ts,L,threads=5):
    n=len(v)
    alpha=np.empty(L);beta=np.empty(L);V=np.empty((L,n))
    w0=np.zeros(n);b=0
    T=time.perf_counter()
    for i in range(L):
        V[i]=v
        w=A@v
        if i:w-=b*w0
        alpha[i]=v@w;w-=alpha[i]*v
        b=math.sqrt(w@w);beta[i]=b
        w0=v;v=w/b
    print('krylov',n,L,b,round(time.perf_counter()-T,2),flush=True)
    e,U=eigh_tridiagonal(alpha,beta[:-1])
    def coeff(t):return (np.exp(-1j*t[:,None]*e)*U[0])@U.T
    def boundary(t):
        with threadpool_limits(limits=threads):
            W=coeff(t)
            q=beta[-1]*abs(W[:,-1])
            s=np.zeros(len(t))
            ix=np.unique(B.indices)
            J=B[:,ix].tocsr()
            Vb=np.empty((L,len(ix)))
            for j in range(L):Vb[j]=V[j,ix]
            for p in range(0,len(t),32):
                w=W[p:p+32]
                for part in (w.real,w.imag):
                    z=J@(np.ascontiguousarray(part)@Vb).T
                    s[p:p+len(w)]+=np.square(z).sum(0)
        return q,np.sqrt(s)
    # Direct measurement of leakage on the temporal mesh, plus quadrature per interval
    sq=np.arange(0,ts[-1]+1.e-9,1/16)
    q,h=boundary(sq)
    from scipy.integrate import cumulative_simpson
    errs=cumulative_simpson(q+h,x=sq,initial=0)
    print('leak',round(time.perf_counter()-T,2),float(q.max()),errs[::16],flush=True)
    C=coeff(ts)
    C0=C.real.copy();C1=C.imag.copy()
    rho=np.zeros((len(ts),35,35),complex)
    dim=n//35
    with threadpool_limits(limits=threads):
        for i in range(0,dim,2048):
            block=np.ascontiguousarray(V.reshape(L,35,dim)[:,:,i:i+2048]).reshape(L,-1)
            for j in range(0,len(ts),64):
                r=C0[j:j+64]@block;s=C1[j:j+64]@block
                rho[j:j+len(r)]+=gram(r,s)
    print('output',round(time.perf_counter()-T,2),np.max(abs(np.trace(rho,axis1=1,axis2=2)-1)),flush=True)
    return dict(rho=rho,alpha=alpha,beta=beta,q=q,leak=h,err=errs,et=sq,t=ts)
def gram(r,s):
    l=len(r)
    x=r.reshape(l,35,-1);y=s.reshape(l,35,-1)
    u=y@x.transpose(0,2,1)
    return x@x.transpose(0,2,1)+y@y.transpose(0,2,1)+1j*(u-u.transpose(0,2,1))
if __name__=='__main__':
    R,a,tmax,L,nt=map(int,sys.argv[1:6])
    A,B,V,d=build(R,a)
    ts=np.arange(0,nt*tmax+1)/nt
    print('built',R,a,A.shape,A.nnz,B.shape,B.nnz,flush=True)
    for k in [0,1]:
        if len(sys.argv)>6 and str(k)not in sys.argv[6:]:continue
        ans=lanczos(A,B,V[k],ts,L)
        np.savez_compressed(home/f'results/R{R}a{a}k{k}.npz',**ans)

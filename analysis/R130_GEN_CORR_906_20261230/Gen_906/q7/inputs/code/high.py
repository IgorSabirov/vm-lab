"""Check late reversals with a matrix-free real Chebyshev solver."""
from pathlib import Path
import os,sys,time,csv,math,numpy as np,ctypes
from scipy.sparse.csgraph import shortest_path
from scipy.special import jv
from numpy.ctypeslib import ndpointer
src,lib,output=map(Path,sys.argv[1:4]);sys.path.insert(0,str(src/'base/src'))
from move import graph,words,occ,hopping,ring,shell
t0=time.time()
X,E=graph('fcc')
dist=shortest_path(sum(E),indices=0,unweighted=True).astype(int)
op=ctypes.CDLL(str(lib.resolve())).cheb
I=ndpointer(np.int32,flags='C_CONTIGUOUS');D=ndpointer(np.float64,flags='C_CONTIGUOUS')
op.argtypes=[ctypes.c_int]*4+[I]*3+[D,I,I,D,D,D]+[ctypes.c_double]*2+[D]*4
op.restype=None
def run(R,w):
    ts=np.array([4.,4.5,4.75,5.] if R<=27 else [4.5,4.75])
    probe=os.getenv('EDGE_SAMPLES')=='1'
    if probe:ts=np.array([3.89,3.92,3.94,3.97,5.65])
    order=np.argsort(dist,kind='stable')
    order=order[w*dist[order]<=R]
    G=len(order);sizes=np.array([math.comb(R-w*dist[i]+3,3)for i in order])
    start=np.r_[0,sizes.cumsum()].astype('int32');d=int(start[-1])
    sp=np.zeros((35,7),np.int32);adj=np.zeros((35,G,10),np.int32)
    sub=[e[order][:,order].tocsr() for e in E]
    for i,H in enumerate(hopping(ring)):
        a=np.where(H)[0];sp[i,:len(a)+1]=[len(a),*a]
        v=sum(sub[k] for k in np.flatnonzero(occ[i]))
        for g in range(G):
            a=v.indices[v.indptr[g]:v.indptr[g+1]];assert len(a)<=9
            adj[i,g,:len(a)+1]=[len(a),*a]
    F=np.ascontiguousarray(.5*np.einsum('ij,kjl->ikl',occ,(X-X.mean(1,keepdims=True))[order]))
    vals=shell(R);index={tuple(p):i for i,p in enumerate(vals)}
    low,up=[np.ascontiguousarray([[index.get(tuple(x+i),bad)for i in s*np.eye(3,dtype=int)]for x in vals],dtype=np.int32)for s,bad in [(-1,-1),(1,len(vals))]]
    sq=np.sqrt(vals);n=vals.sum(1).astype(float)
    # Quadratic form bounds for K+T and N+F.(a+a+), by completing squares and Cauchy.
    ang=max(sp[:,0]+.5*adj[:,:,0].max(1));f=np.linalg.norm(F,axis=2).max()
    lo=-ang-f*f;hi=R+ang+2*f*np.sqrt(R);center=(hi+lo)/2;scale=(hi-lo)/2
    m=math.ceil(1.3*scale*ts.max())+34
    deg=np.arange(m+1)
    coeff=(2*jv(deg[:,None],scale*ts[None,:]))*np.where((deg+1)%4<2,1.,-1.)[:,None]
    coeff[0]*=.5
    print(R,w,d,G,lo,hi,m,abs(coeff[-1]).max(),flush=True)
    y=np.zeros((35,d,2))
    y[words.index(21),0,0]=1;y[words.index(84),0,1]=1
    out=np.zeros((len(ts),2,35,d,2))
    op(d,G,m,len(ts),start,sp,adj,F,low,up,sq,n,coeff,center,scale,np.zeros_like(y),y,np.empty_like(y),out)
    del y
    print('vectors',time.time()-t0,flush=True)
    # Compute all six pure-state means from two columns. Block by shape radius.
    with open(output/(('edge' if probe else 'high')+f'{R}w{w}.csv'),'w')as fp:
        tab=None
        for t,U in zip(ts,out):
            x=U[0]+1j*U[1]
            if os.environ.get("FIELD_SNAPSHOT") and R==23 and t in (4.,4.5,5.):
                np.save(Path(os.environ["FIELD_SNAPSHOT"])/f"v{R}_{round(t*4)}.npy",x.reshape(-1,2))
            for name in ('135','357','+','-','+i','-i'):
                if probe and name!='-':continue
                if name in ('135','357'):a=x[:,:,int(name=='357')]
                else:a=(x[:,:,0]+{'+':1,'-':-1,'+i':1j,'-i':-1j}[name]*x[:,:,1])/np.sqrt(2)
                norm=N=0;f0=np.zeros(3);a0=np.zeros(3,complex);z=0j
                for l in np.unique(sizes):
                    gg=np.flatnonzero(sizes==l);b=start[gg[0]];e=start[gg[-1]+1]
                    v=a[:,b:e].reshape(-1,l)
                    force=F[:,gg,:].reshape(-1,3)
                    p=abs(v)**2;norm+=p.sum();N+=p.sum(0)@n[:l];f0+=p.sum(1)@force
                    for j in range(3):
                        mask=np.flatnonzero(low[:l,j]>=0)
                        q=np.einsum('ik,ik,k->i',v[:,low[mask,j]].conj(),v[:,mask],sq[mask,j])
                        a0[j]+=q.sum();z+=force[:,j]@q
                assert abs(norm-1)<2.e-10,norm
                c=z-f0@a0
                row=dict(R=R,w=w,t=t,label=name,norm=norm,n=N,nfl=N-np.vdot(a0,a0).real,J=-2*z.imag,Jfl=-2*c.imag,ReC=c.real,ImC=c.imag,Lint=2*z.real)
                if tab is None:tab=csv.DictWriter(fp,fieldnames=list(row));tab.writeheader()
                tab.writerow(row);fp.flush()
                if name in ('357','-'):print(name,t,N,row['J'],row['Jfl'],time.time()-t0,flush=True)
if __name__=='__main__':
    for r in sys.argv[4:]:run(*map(int,r.split('/')))

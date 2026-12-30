"""Test the same six-dimensional code using one extra diagonal observable."""
from run import seed,step,info,np,save,law
from functools import lru_cache
@lru_cache(None)
def relation(x):
    h=lambda m:(m>>2).bit_count()
    l=lambda m:(m&3).bit_count()
    pairs=list(zip(x,x[1:]+x[:1]))
    f=sum(h(i)*l(j) for i,j in pairs);r=sum(l(i)*h(j) for i,j in pairs)
    return (f,r,f+r,f-r)
def real(A):
    j=np.triu_indices(6,1)
    return np.r_[np.diag(A).real,np.sqrt(2)*A[j].real,np.sqrt(2)*A[j].imag]
def sv(rows):
    z=np.linalg.svd(rows,compute_uv=False);k=int(np.sum(z>1.e-10))
    return k,z[k-1],z[k] if k<len(z) else 0.
def observe(w):
    A,n,l,c=info(w)
    assert np.max(abs(A.conj().T@A-np.eye(6)))<1.e-11
    r=np.array([relation(tuple(m for _,m in x))for x in w])
    return [real(A.conj().T@(y[:,None]*A))for y in (n,*r.T)]
def run(g,T=15):
    v0,p=seed(-3,g)
    start={x:a for x,a in zip(v0,np.eye(6,dtype=complex))}
    history={};ranks=[]
    for s in (1,-1):
        v=start
        for t in range(T+1):
            history[t*s]=observe(v)
            if t<T:v=step(v,s,g)
    for s in (0,-1,1):
        for t in range(T+1):
            times=range(-t,t+1) if s==0 else [s*k for k in range(t+1)]
            for name,indices in {'N':[0],'N,f':[0,1],'N,r':[0,2],'N,f+r':[0,3],'N,f-r':[0,4],'N,f,r':[0,1,2],'f':[1],'f+r':[3],'f-r':[4]}.items():
                rows=[real(np.eye(6))]+[history[i][j] for i in times for j in indices]
                k,a,b=sv(rows)
                ranks.append(dict(g=g,s=s,t=t,obs=name,rank=k,sv_last=a,sv_next=b))
                if t==T:print(s,name,k,round(a,7),next((i['t']for i in ranks if i['s']==s and i['obs']==name and i['rank']==36),'-'))
    return ranks,history
if __name__=='__main__':
    A,H=run(.5,19)
    for g in (0.,.48,.52):A+=run(g,15)[0]
    save('relations',A)

"""Pull back each signed channel, eliminate integer rows, compare with independent push-forward SVD."""
import sys, csv, math
from pathlib import Path
import numpy as np
D=Path(sys.argv[1]);D.mkdir(exist_ok=True,parents=True)
def observe(i,n,mask):
    site,sign=divmod(i,2)
    if site<n:
        return 2*(n+(site-1+2*sign)%n)+sign
    u=site-n
    return 2*u+(sign^((mask>>u)&1))
def rows(n,m,t):
    for i in range(2*n):
        a=2*i;b=a+1
        for _ in range(t):
            a=observe(a,n,m);b=observe(b,n,m)
        x={}
        for c in (a,b):
            j,s=divmod(c,2); x[j]=x.get(j,0)+1-2*s
        yield {k:v for k,v in x.items() if v}
def exact(n,masks):
    basis={};out=[2*n]
    for t in range(1,7):
        for m in masks:
            for x in rows(n,m,t):
                while x:
                    j=min(x)
                    if j not in basis:
                        basis[j]=x;break
                    y=basis[j]
                    r={k:x.get(k,0)*y[j]-y.get(k,0)*x[j] for k in x.keys()|y.keys()}
                    den=math.gcd(*r.values()) or 1
                    x={k:a//den for k,a in r.items() if a}
        out.append(2*n-len(basis))
    return out
def direct(n,masks):
    # Push forward the 2n coordinate preparations. No pull-back code or symbolic rank.
    Z=[]
    for m in masks:
        I=np.eye(2*n)
        g=np.stack([I[:n],-I[:n]],axis=1)
        e=np.stack([I[n:],-I[n:]],axis=1)
        flip=[i for i in range(n) if m&(1<<i)]
        out=[]
        for _ in range(6):
            g,e=np.stack([np.roll(e[:,0],1,axis=0),np.roll(e[:,1],-1,axis=0)],axis=1),g
            e[flip]=e[flip,::-1]
            out.append(np.vstack((g.sum(1),e.sum(1))))
        Z.append(out)
    z=np.concatenate(Z,axis=1).reshape(-1,2*n)
    ans=[2*n]
    for t in range(1,7):
        sv=np.linalg.svd(z[:2*n*t*len(masks)],compute_uv=False)
        assert np.count_nonzero(sv>1e-9)==np.count_nonzero(sv>1e-7)==np.count_nonzero(sv>1e-11)
        ans.append(2*n-int((sv>1e-9).sum()))
    return ans
def expected(n,m):
    p=math.gcd(n,2)
    q=sum(len({(m>>i)&1 for i in range(a,n,p)})==1 for a in range(p))
    r=p if p==q else 0
    return [2*n,n+p,2*p,p+q,2*q,q+r,2*r]
def two(n,v):
    if v%2: return [2*n,n+2,2,0,0,0,0]
    if n==4: return expected(n,1)
    return [2*n,n+2,3,2,1,0,0]
def tests():
    for n in range(3,33):
        for m in (range(2**n) if n<=10 else [0]+[1<<i for i in range(n)]+[3]):
            yield n,(m,),expected(n,m)
        if n%2==0:
            for v in range(1,n):
                yield n,(1,1<<v),two(n,v)
with (D/'rank.csv').open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['n','masks_decimal']+[label+str(t) for label in ['exact_','svd_','theory_'] for t in range(7)])
    for k,(n,m,a) in enumerate(tests(),1):
        b=exact(n,m);c=direct(n,m)
        w.writerow([n,' '.join(map(str,m))]+b+c+a)
        assert a==b==c,(n,m,a,b,c)
print('Rank comparisons:',k,'cases,',k*7,'dimensions. Exact integer, SVD and formula agree.')

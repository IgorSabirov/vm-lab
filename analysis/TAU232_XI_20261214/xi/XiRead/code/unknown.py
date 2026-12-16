"""Can two different preparations compensate for two distinct single-switch locations?"""
import csv,sys
from pathlib import Path
import numpy as np
D=Path(sys.argv[1]);D.mkdir(exist_ok=True,parents=True)
def build(n,v):
    x=np.repeat(np.eye(2*n,dtype=int),2,axis=0);x[1::2]*=-1
    a=np.arange(4*n).reshape(2,n,2)
    perm=a.copy()
    perm[0,:,0]=np.roll(a[1,:,0],1)
    perm[0,:,1]=np.roll(a[1,:,1],-1)
    perm[1]=a[0]
    perm[1,v]=a[0,v,::-1]
    init=x.copy();r=[]
    for _ in range(4*n):
        x=x[perm.ravel()]
        r.append(x[0::2]+x[1::2])
    assert np.array_equal(x,init)
    return np.vstack(r)
def rk(x):
    # kernel of x.T x equals kernel of x. Also check directly via exact equations for full rank on restricted spans.
    val=np.linalg.eigvalsh(x.T.astype(float)@x)
    assert (abs(val)<1e-8).sum()==(abs(val)<1e-6).sum()
    return int((val>1e-8).sum())
with (D/'unknown.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['n','w','joint','same_h','excess','first_diag_if_identified'])
    for n in range(3,33):
        A=build(n,0)
        for i in range(1,n//2+1):
            B=build(n,i)
            C=np.column_stack((A,-B));E=A-B
            a=4*n-rk(C);b=2*n-rk(E)
            first=-1
            if a==b:
                # The projection of nested joint kernels on h-h' decreases.
                l=0;u=4*n
                while l+1<u:
                    p=(l+u)//2
                    if 4*n-rk(C[:2*n*p])==2*n-rk(E[:2*n*p]):u=p
                    else:l=p
                first=u
            w.writerow([n,i,a,b,a-b,first])
            if n<=12 or a!=b: print(n,i,a,b,a-b,first)

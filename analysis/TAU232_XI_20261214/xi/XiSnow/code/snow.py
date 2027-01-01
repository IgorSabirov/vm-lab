"""Integer schedule search. Synthetic mechanisms, not municipal data."""
from pathlib import Path
from itertools import permutations
import csv,sys,random,json
import numpy as np
D=Path(sys.argv[1]);D.mkdir(parents=True,exist_ok=True)
N=5
P=np.array(list(permutations(range(N))),dtype=int)
K=len(P);I=np.arange(K);R=I[:,None];C=I[None,:]
def as_text(a):return ' '.join(map(str,a))
def times(y,p,base):
    old=np.full(K,base);v=np.zeros_like(old);t=np.zeros(K,dtype=int)
    res=np.zeros((K,N),dtype=int)
    for target in P.T:
        t=t+abs(target-old)+abs(y[target]-v)+p[target]
        old=target;v=y[target]
        res[I,target]=t
    return res
def alone(A):
    return min(range(K),key=lambda a:(A[a].sum(),max(A[a]),a))
def solve(y,p,q):
    A=times(y,p,0);B=times(y,q,4)
    a,b=alone(A),alone(B)
    T=np.maximum(A[:,None,:],B[None,:,:]);T0=T[a,b]
    aa=A.max(1);bb=B.max(1)
    feasible=(aa[:,None]<=aa[a])&(bb[None,:]<=bb[b])&(A[:,0,None]<=A[a,0])&(B[None,:,0]<=B[b,0])&(T<=T0).all(axis=2)
    cost=T.sum(axis=2);dur=aa[:,None]+bb[None,:]
    def best(M,Z):
        ok=M.copy();ok[a,b]=True
        low=Z[ok].min()
        ties=np.count_nonzero(ok&(Z==low))
        if low==Z[a,b]:return a,b,ties
        ok&=Z==low
        opt=np.argmin(np.where(ok,dur,10000))
        return *divmod(int(opt),K),ties
    base=np.zeros_like(feasible);base[a,b]=True
    same=feasible&(R==C)
    swap=feasible&((((P!=P[a]).sum(1)[:,None]==2)&(C==b))|(((P!=P[b]).sum(1)[None,:]==2)&(R==a)))
    L20=np.maximum(0,20-abs(A[:,None,:]-B[None,:,:]))
    M20=feasible&(L20>=L20[a,b]).all(axis=2)
    plans={'base':(a,b,1),'common':best(same,cost),'swap':best(swap,cost),'joint':best(feasible,cost),'win20':best(M20,-L20.sum(axis=2))}
    result=[]
    for tag,(i,j,tie) in plans.items():
        x,z=A[i],B[j];d=abs(x-z)
        assert feasible[i,j] and cost[i,j]<=cost[a,b]
        assert int(2*cost[i,j])==sum(x)+sum(z)+sum(d)
        result.append([tag,i,j,as_text(P[i]),as_text(P[j]),as_text(x),as_text(z),as_text(T[i,j]),cost[i,j],aa[i],bb[j],sum(d),tie,*(sum(np.maximum(0,L-d)) for L in [10,20,40])])
    return result
refs=solve(np.zeros(N,dtype=int),np.full(N,5),np.full(N,5))
# The base points are at the two sides of the grid. Use co-located points for the exact zero-distance control below.
def flat():
    t=np.argsort(P,axis=1)*5+5
    v=np.maximum(t[:,None,:],t[None,:,:]).sum(2)
    assert v.min()==75 and np.all(np.diag(v)==75)
    return int(v.min())
print('Flat control, min and baseline =',flat())
hdr='case plan ai bi orderA orderB readyA readyB route_ready sum_open endA endB mismatch optimal_count access10 access20 access40'.split()
with open(D/'Minputs.csv','w',newline='') as ifile,open(D/'Mresults.csv','w',newline='') as ofile:
    ui=csv.writer(ifile);uo=csv.writer(ofile);ui.writerow('case y workA workB'.split());uo.writerow(hdr)
    for k in range(512):
        g=random.Random(20261213+k)
        y=np.array([g.randint(0,2) for _ in range(5)])
        p,q=(np.array([g.randint(4,10) for _ in range(5)]) for _ in (0,1))
        ui.writerow([k,*map(as_text,(y,p,q))])
        for row in solve(y,p,q):uo.writerow([k,*row])

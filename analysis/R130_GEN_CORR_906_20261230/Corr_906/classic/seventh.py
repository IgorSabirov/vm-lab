"""Use only the measured lengths. No extra channel in the evolution."""
import numpy as np,sys,csv,itertools
from pathlib import Path
from fractions import Fraction as F
from math import comb
base=Path(__file__).resolve().parent.parent/'ring'
sys.path.insert(0,str(base))
from cumulants import fft,combine,D,by,norm,idx,N
dst=Path(sys.argv[1]);dst.mkdir(exist_ok=True)
Z=np.fromfile(base/'results/colors.bin','<u2').reshape(2,2,729,258,2).astype('int64')
# K(Y,X_S) from the partition containing Y, exact units N^(1+|S|).
meta=[]
for l in range(1,7):
    for q in by[l]:
        a=[u*3**(5-i) for i,u in enumerate(D[q])if u]
        meta.append((q,N**l,[(q-sum(B),sum(B),N**(m-1))for m in range(1,l+1)for B in itertools.combinations(a,m)]))
def mixed(X,Y):
    g=fft(np.bincount(X,minlength=N));P=np.zeros(N,dtype=int);np.add.at(P,X,Y);y=fft(P);k=[None]*N
    k[0]=y[0]
    for q,scale,sub in meta:
        a,b=y[q];a*=scale;b*=scale
        for v,u,r in sub:
            c,d=combine(*k[v],*g[u])
            a-=r*c;b-=r*d
        k[q]=(a,b)
    return k
def write(name,columns,rows):
    with open(dst/(name+'.csv'),'w')as f:
        w=csv.writer(f);w.writerow(columns.split());w.writerows(rows)
rows=[];cum=[];diff=[]
for h,pt in enumerate(['7BC','46980']):
    x=Z[h,0,:,0,0]
    assert len(set(x))==729
    lens=lambda t:Z[h,int(t<0),:,abs(t),1]
    def transform(v):
        a=np.zeros(N,int);a[x]=v
        return fft(a)
    # Orthogonal projections of future-minus-past length onto initial colors, no fitted weight.
    for t in range(1,258):
        L=lens(t)-lens(-t)
        Y=transform(L);s=[sum(norm(*Y[i])for i in u)for u in by]
        assert sum(s)==N*int(L@L)
        rows.append([pt,t,*[str(F(v,4*N**2))for v in s],sum(Y[i]!=(0,0)for i in by[6])])
    for q in [1,3,5,7]:
        y=sum((-1)**j*comb(q,j)*lens(q-2*j)for j in range(q+1))
        T=transform(y)
        diff.append([pt,q,str(F(int(sum(y)),N*2**q)),sum(T[i]!=(0,0)for i in by[6]),str(F(sum(norm(*T[i])for i in by[6]),(N*2**q)**2))])
    for t in range(-8,9):
        c=Z[h,int(t<0),:,abs(t),0];v=lens(t+1)-lens(t-1)
        K=mixed(c,v)
        if t==0:
            raw=transform(v)
            assert all(tuple(a*N**6 for a in raw[i])==K[i] for i in by[6])
        cum.append([pt,t,*[sum(K[i]!=(0,0)for i in ix) for ix in by[1:]],str(F(sum(norm(*K[i])for i in by[6]),4*N**14))])
write('length','pattern tau order0 order1 order2 order3 order4 order5 order6 n6',rows)
write('mixed','pattern t n2 n3 n4 n5 n6 n7 norm2_K7',cum)
write('differences','pattern order mean n6 norm2_6',diff)
print(diff);print([x for x in cum if -3<=x[1]<=3]);print([x for x in rows if x[1]<=4])

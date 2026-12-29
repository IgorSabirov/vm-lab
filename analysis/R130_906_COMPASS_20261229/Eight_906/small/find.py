from pathlib import Path
import sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from blocks import *
def D(z):return any(q in (3,12) or (q,z[(i+1)%len(z)][1]) in ((1,2),(8,4)) for i,(_,q) in enumerate(z))
def row(V):
    s={}
    for i,j in [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]:
        a,b=V[i],V[j]
        v=O
        for z in a.keys()&b.keys():
            if D(z):v=add(v,mul(conj(a[z]),b[z]))
        s[i,j]=v
    return (s[0,0][0]-s[2,2][0],s[1,1][0]-s[2,2][0],*(2*y for k in [(0,1),(0,2),(1,2)]for y in s[k]),s[2,2][0])
def rank_add(d,x):
    for i in range(len(x)):
        u=x[i]
        if not u:continue
        if i not in d:d[i]=x;return True
        v=d[i]
        x=tuple(a*v[i]-b*u for a,b in zip(x,v))
        x=tuple(a//(gcd(*x)or 1) for a in x)
    return False
def seeds(n,colors=(4,10,8)):
    for i in range(1,n):
        for j,k in product(range(n),repeat=2):
            if j==k:continue
            z=[0]*n;z[i]=colors[0];z[j]+=colors[1];z[k]+=colors[2]
            yield z
def test(w,h=10,law='joint',fast=True):
    K=Kernel(len(w),1,law);p={}
    for d in [1,-1]:
        p[d]=[{tuple(enumerate([w[0]+c]+w[1:])):E}for c in [1,4,5]]
    piv={};arr=[]
    for t in range(h+1):
        for d in ([1,-1] if t else [1]):
            if t:p[d]=[K.power(v,d)for v in p[d]]
            a=row(p[d]);u=rank_add(piv,a[:8]);arr.append((d*t,len(piv),u,a))
            if fast and len(piv)==8:return arr
        if fast and t>=6 and len(piv)<2*t-11:return arr
    return arr
if __name__=='__main__':
 best=0
 for colors in [(4,10,8),*product((1,4,5),(2,8,10),(2,8,10))]:
    for n in range(2,5):
        for w in seeds(n,colors):
            arr=test(w)
            if arr[-1][1]>best:
                best=arr[-1][1]
                print(w,best,[a[0]for a in arr if a[2]],flush=True)
                if best==8:sys.exit(0)

"""Independent check by following individual signed labels. Integer elimination of the joined sparse rows."""
from pathlib import Path
import math,itertools,csv,sys
D=Path(sys.argv[1]);observed=list(csv.DictReader((D/'unknown.csv').open()))
def step(x,n,v):
    y={}
    for (layer,i,s),val in x.items():
        k=(0,(i+s)%n,s) if layer else (1,i,-s if i==v else s)
        y[k]=val
    return y
def basis(n):
    return {(l,i,s):(i+n*l+1)*s for l,i,s in itertools.product(range(2),range(n),(-1,1))}
def obs(x,n):
    return tuple((x[l,i,1],x[l,i,-1]) for l in (0,1) for i in range(n))
def add(piv,a,b,off):
    x={}
    for row,sg,shift in ((a,1,0),(b,-1,off)):
        for j in row:
            i=abs(j)-1+shift
            x[i]=x.get(i,0)+(sg if j>0 else -sg)
    x={i:z for i,z in x.items() if z}
    while x:
        k=min(x)
        if k not in piv:piv[k]=x;break
        y=piv[k]
        r={i:x.get(i,0)*y[k]-y.get(i,0)*x[k] for i in x.keys()|y.keys()}
        d=math.gcd(*r.values()) or 1
        x={i:z//d for i,z in r.items() if z}
def work(n,w):
    piv={};same={};t0=-1
    x=y=basis(n)
    for t in range(1,2*n+3):
        x=step(x,n,0);y=step(y,n,w)
        for a,b in zip(obs(x,n),obs(y,n)):
            add(piv,a,b,2*n);add(same,a,b,0)
        if 4*n-len(piv)==2*n-len(same) and t0<0:t0=t
    return 4*n-len(piv),2*n-len(same),t0
def named(x,h):
    return [sum(h[abs(j)-1]*(1 if j>0 else -1) for j in pair) for pair in obs(x,len(h)//2)]
def fmt(h):return ''.join('+' if a==1 else '-' for a in h)
def J(h):return tuple(-h[4*l+(i+2)%4] for l in range(2) for i in range(4))
with (D/'unknown_exact.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['n','offset','joint_exact','same_exact','first_exact','joint_predicted','same_predicted'])
    for r in observed:
        n,i=int(r['n']),int(r['w'])
        exc=(n,i)==(4,2)
        a,b,t=work(n,i)
        pred=2*((math.gcd(n,2*i)-1)//2)
        pa,pb=(8,4) if exc else (pred,pred)
        assert (a,b,t)==(int(r['joint']),int(r['same_h']),int(r['first_diag_if_identified'])) and (a,b)==(pa,pb)
        w.writerow([n,i,a,b,t,pa,pb])
print('Exact joint ranks compared with full-period Gram matrices:',len(observed))
with (D/'twins.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['t','v','h','w','Jh','z_v','z_w'])
    x=y=basis(4);h=(1,-1,1,1,1,1,1,1)
    vectors=list(itertools.product((1,-1),repeat=8))
    for t in range(16):
        for a in vectors:
            assert named(x,a)==named(y,J(a))
        w.writerow([t,0,fmt(h),2,fmt(J(h)),' '.join(map(str,named(x,h))),' '.join(map(str,named(y,J(h))))])
        x=step(x,4,0);y=step(y,4,2)
    assert x==y==basis(4)
    print('Square: 256 pairs x 16 steps. Distinct projective directions:',sum(a!=J(a) and tuple(-j for j in a)!=J(a) for a in vectors))

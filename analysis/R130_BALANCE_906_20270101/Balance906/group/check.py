"""Reproduce the two signatures in rings.py and certify the compact C++ witnesses."""
from itertools import product
from collections import Counter
import csv, json, math
from pathlib import Path
import rings as R
ROOT=Path(__file__).resolve().parent
if not __debug__: raise RuntimeError("Enable assertions")

def Q(w): return R.Q(w)
def D(w): return R.D(w,1)
def F(w): return Q(D(w))
def B(w): return R.D(R.Q(w,-1),-1)
def U(w): return w[::-1]
def mu(w): return tuple(R.mir(x) for x in w)
def J(w): return Q(U(w))
def K(w): return Q(mu(w))
def S(w): return w[1:]+w[:1]
def cyc(w): return min(w[i:]+w[:i] for i in range(len(w)))

def lower(n):
    cnt=Counter()
    witness={}
    for w in product(range(16),repeat=n):
        assert D(D(D(D(w))))==w and mu(D(mu(w)))==R.D(w,-1)
        assert mu(Q(mu(w)))==S(R.Q(w,-1))
        assert U(D(U(w)))==R.D(w,-1)
        assert U(Q(U(w)))==R.Q(w,-1)
        assert J(J(w))==w and J(F(J(w)))==B(w)
        assert K(K(w))==S(w) and K(F(w))==S(B(K(w)))
        assert Q(D(w))==B(F(F(w)))
        y=B(w)
        m=mu(F(mu(w)))
        for key,p,q in [('mu',m,y),('U',U(F(U(w))),y),('DQ',D(Q(w)),F(w))]:
            if p==q:continue
            cnt[key+'_indexed']+=1
            if cyc(p)!=cyc(q):
                cnt[key+'_mod_rot_raw']+=1
                cnt[key+'_mod_rot_classes']+=int(cyc(w)==w)
                witness.setdefault(key,[R.out(w),R.out(p),R.out(q)])
        cnt['indexed']+=1
        cnt['classes']+=int(cyc(w)==w)
        cnt['D_squared_diff']+=int(D(D(w))!=w)
    return dict(n=n,counts=dict(sorted(cnt.items())),examples=witness)

def hist(z,s,num):
    result=[]
    for i in range(num):
        result.append([len(z[0]),R.out(z[0]),R.out(z[1])])
        if i+1<num: z=R.step(z,s)
    return result

def lengths(z,s,num):
    return tuple(i[0] for i in hist(z,s,num))

def traces():
    result=[]
    for g,w,s in [('3','0',1),('C','0',1),('F','0',-1),('1F','20',-1),('7C','20',1),('3CC','100',1),('0ED','100',-1),('00'+'C'*7,'31'+'0'*7,1)]:
        result.append(dict(sign=s,trajectory=hist((R.read(g),R.read(w)),s,6)))
    return result

def census():
    freq={}
    with (ROOT/'lengths.csv').open() as f:
        for r in csv.DictReader(f):
            n=int(r['n'])
            seq=tuple(int(r['n'+str(j)]) for j in range(6))
            sign=int(r['sign'])
            values=[int(r[k]) for k in ('indexed','cyclic','indexed_nonempty','cyclic_nonempty')]
            for j in range(2):
                suffix=['','_nonempty'][j]
                if not values[2*j]:continue
                g=R.read(r['g'+suffix])
                w=R.read(r['w'+suffix])
                assert len(w)==len(g)==n and (not j or any(w))
                assert lengths((g,w),sign,6)==seq
            for t in range(2,7):
                dst=freq.setdefault((n,sign,t),{})
                k=seq[:t]
                dst[k]=tuple(a+b for a,b in zip(dst.get(k,(0,0,0,0)),values))
    selected=[(1,2,2),(1,2,3),(1,2,3,4),(2,3,4,5),(2,3,3,4,3),(3,5,5,5),(3,4,6,7)]
    by_length=[]
    for n in range(1,4):
        for t in range(2,7):
            row=dict(n=n,frames=t)
            for s,name in [(1,'forward'),(-1,'inverse')]:
                freq1,freq2=freq[n,s,t],freq[n,-s,t]
                assert sum(a[0] for a in freq1.values())==256**n
                assert sum(a[1] for a in freq1.values())==sum(256**math.gcd(n,j) for j in range(n))//n
                assert sum(a[2] for a in freq1.values())==256**n-16**n
                assert sum(a[3] for a in freq1.values())==sum(256**math.gcd(n,j)-16**math.gcd(n,j) for j in range(n))//n
                row[name]=dict(number=len(freq1),exclusive=len(set(freq1)-set(freq2)),
                      exclusive_nonempty_min_n=sum(p not in freq2 and min(p)>=n and a[2]>0 for p,a in freq1.items()))
            by_length.append(row)
    return dict(counts=by_length,columns=['indexed','cyclic','indexed_nonempty','cyclic_nonempty'],
        examples=[dict(seq=p,forward=freq[p[0],1,len(p)].get(p,[0]*4),inverse=freq[p[0],-1,len(p)].get(p,[0]*4)) for p in selected])

def recover(pre,low):
    # Preimage under Q^-1 L^-1 of the word about to be split.
    return R.L(Q(pre),1,'G'), Q(low)

def doubled(n):
    counts=[Counter(),Counter()]
    for pre in product((3,12),repeat=n):
        zero=(0,)*n
        nx=sum(int(x==3 and pre[i-1]==3) for i,x in enumerate(pre))
        ny=n-sum(int(x==12 and pre[i-1]==3) for i,x in enumerate(pre))
        assert lengths((pre,zero),1,3)==(n,2*n,2*n+nx)
        assert lengths(recover(pre,zero),-1,3)==(n,2*n,2*n+ny)
        counts[0][nx]+=1
        counts[1][ny]+=1
    assert set(counts[0])==set(range(n-1))|{0,n}
    assert set(counts[1])==set(range((n+1)//2,n+1))
    return dict(n=n,forward=dict(sorted(counts[0].items())),inverse=dict(sorted(counts[1].items())))

def bound(n,k,a):
    # Equality witness after inverse first step n -> n+k, with a occupied lower positions.
    m=n-k
    assert n<=2*k<=2*n and 0<=a<=m
    if not m:
        pre=(3,12)*(n//2)+(12,)*(n%2)
        low=(0,)*n
    else:
        pre=(0,12)*m+(3,12)*((k-m)//2)+(12,)*((k-m)%2)
        low=(2,0)*a+(0,)*(n-2*a)
    z=recover(pre,low)
    mid=R.step(z,-1)
    assert sum(map(bool,mid[1]))==a
    seq=lengths(z,-1,3)
    assert seq==(n,n+k,n+k+(4*k-3*n+1)//2+a)
    return seq

def bound_controls():
    number=0
    for n in range(1,34):
        for k in range((n+1)//2,n+1):
            for a in range(n-k+1):
                bound(n,k,a)
                number+=1
    return number

if __name__=='__main__':
    data=dict(census=census(),traces=traces(),saturated=[doubled(n) for n in range(1,12)],
       equality_checks=bound_controls(),lower=[lower(n) for n in range(1,5)])
    print(json.dumps(data,indent=2))

"""Independent named-ring implementation. No imports from qsrc.
Gaussian integer numerators, factor 4**min(nA,nB) per time step.
A name ID is an interned reduced tree, with no hashes as identity.
"""
from itertools import product
from functools import lru_cache
from math import gcd
O=(0,0)
E=(1,0)
def mul(x,y):
    a,b=x;c,d=y
    return (a*c-b*d,a*d+b*c)
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def neg(x):return (-x[0],-x[1])
def conj(x):return (x[0],-x[1])
def norm(x):return x[0]*x[0]+x[1]*x[1]
def dot(row,x):return tuple(map(sum,zip(*(mul(a,b) for a,b in zip(row,x)))))
def primitive(v):
    n=gcd(*(a for x in v for a in x)) or 1
    return tuple((a//n,b//n) for a,b in v)
def append_rank(piv,row):
    """Exact fraction-free elimination over Q(i). Return True on a new pivot."""
    row=primitive(row)
    for j in range(len(row)):
        if row[j]==O:continue
        if j not in piv:piv[j]=row;return True
        p=piv[j]
        row=primitive(tuple(add(mul(p[j],x),neg(mul(row[j],y))) for x,y in zip(row,p)))
    return False
def word(z):return ''.join('%X'%v for _,v in z)
def counts(z):return tuple(sum(bool(m&k) for _,m in z) for k in (5,10))
def rot(L):
    j=min(range(len(L)),key=lambda i:L[i][0])
    return tuple(L[j:]+L[:j])
def S(m):return ((m&3)<<2)|(m>>2)
def C(m,d):
    # Reversible bit law on occupied encounters, and its algebraic inverse.
    return S(m)^((m&12) if d>0 else (m&3))
@lru_cache(None)
def gate(m,law,d):
    if not (m&5 and m&10):return ((S(m),(4,0)),)
    if law=='G':return ((C(m,d),(4,0)),)
    if law=='joint':
        if S(m)==C(m,d):return ((S(m),(4,0)),)
        return ((S(m),(2,2*d)),(C(m,d),(2,-2*d)))
    assert law in ('plus','minus')
    sg=1 if law=='plus' else -1
    def leg(k):
        # Before S, a colour with current bit set can toggle its past bit.
        b=(m if d>0 else S(m)) & (5*k)
        def end(b):return S(b) if d>0 else b
        if not b&(4*k):return ((end(b),(2,0)),)
        return ((end(b),(sg,d*sg)),(end(b^k),(sg,-d*sg)))
    return tuple((x+y,mul(a,b)) for (x,a),(y,b) in product(leg(1),leg(2)))
class Ring:
    def __init__(self,start):
        self.names=[];self.index={}
        self.start=tuple((self.put('atom',i),int(c,16)) for i,c in enumerate(start))
        self.flux=counts(self.start)
        self.k=min(self.flux)
        self.D=4**self.k
    def put(self,*x):
        if x not in self.index:
            self.index[x]=len(self.names);self.names.append(x)
        return self.index[x]
    def half(self,u,r):
        a=self.names[u]
        if a[0]=='pair':return a[1+r]
        return self.put('R' if r else 'L',u)
    def join(self,u,v):
        a=self.names[u];b=self.names[v]
        if a[0]=='L' and b==('R',a[1]):return a[1]
        return self.put('pair',u,v)
    def geom(self,z):
        # Rotate away a possible merger across the distinguished edge.
        if (z[-1][1],z[0][1]) in ((1,2),(8,4)):z=z[-1:]+z[:-1]
        result=[];it=iter(z);here=next(it,None)
        while here:
            u,m=here;here=next(it,None)
            if m in (3,12):
                l,r=(1,2) if m==3 else (8,4)
                result.extend(((self.half(u,0),l),(self.half(u,1),r)))
            elif here and (m,here[1]) in ((1,2),(8,4)):
                result.append((self.join(u,here[0]),m+here[1]));here=next(it,None)
            else:result.append((u,m))
        return tuple(result)
    def move(self,z,d):
        result=[]
        for (u,m),(v,q) in zip(z,z[1:]+z[:1]):
            name=self.join(self.half(u,1),self.half(v,0))
            value=(m&10)|(q&5) if d==1 else (m&5)|(q&10)
            result.append((name,value))
        return tuple(result)
    def edges(self,z,law,d):
        v=self.move(self.geom(z),1) if d==1 else z
        opts=[gate(m,law,d) for u,m in v]
        for choice in product(*opts):
            amp=(self.D,0);a=[]
            for (u,_),(b,c) in zip(v,choice):
                a.append((u,b))
                if c!=(4,0):
                    r,s=mul(amp,c)
                    assert r%4==s%4==0
                    amp=(r//4,s//4)
            y=rot(a if d==1 else self.geom(self.move(tuple(a),-1)))
            yield y,amp
def check_local():
    for law in ['joint','plus','minus','G']:
        for d in [1,-1]:
            for i in range(16):
                row=dict(gate(i,law,d))
                assert sum(norm(v) for v in row.values())==16
                for j in range(16):
                    assert row.get(j,O)==conj(dict(gate(j,law,-d)).get(i,O))
                    col=dict(gate(j,law,d))
                    assert dot([conj(v) for v in row.values()],[col.get(k,O) for k in row])==((16,0) if i==j else O)


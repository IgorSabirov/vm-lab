"""Local tagged unitary, Gaussian integer numerators. Reduced names are exact interned trees."""
from functools import lru_cache
from itertools import product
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
def counts(z):return tuple(sum(bool(m&k) for _,m in z) for k in (5,10))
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


@lru_cache(None)
def local(m,law,d):
    """Both-leg amplitude in units of 1/4, d = +1 or -1."""
    if law=='S' or not (m&5 and m&10):
        return ((S(m),(4,0)),)
    if law=='solo':
        # Forward W_- C^{-1} S.  Its adjoint is S C W_-^dagger.
        if d==1: return gate(C(S(m),-1),'minus',1)
        return tuple((S(C(y,1)),a) for y,a in gate(m,'minus',-1))
    return gate(m,law,d)


@lru_cache(None)
def rule(m,law,d):
    c=m&15; t=m&48
    default='G' if law in ('G','minus','plus') else 'S'
    if not t or law in ('G','S') or not (c&5 and c&10):
        return ((t|local(c,default,d)[0][0],E),)
    if t==48:
        return tuple((t|y,a) for y,a in local(c,law,d))
    # Factorized quantum leg, partner supplied in a deterministic 1->2
    # transition (or 2->1 on reverse) to extract the leg from local().
    mask=5 if t==16 else 10
    partner=15^mask
    c2=(c&mask)|((3 if d==1 else 12)&partner)
    fixed=local(c,default,d)[0][0]&partner
    opts=[]
    for y,(a,b) in local(c2,law,d):
        assert a%2==b%2==0
        opts.append((t|fixed|(y&mask),(a//2,b//2)))
    return tuple(opts)

@lru_cache(None)
def scale(m,law,d):
    return 1 if (not (m&5 and m&10) or law in ('S','G')) else 2**(m>>4).bit_count()


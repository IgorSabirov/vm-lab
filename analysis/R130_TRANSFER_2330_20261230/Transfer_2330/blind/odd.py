"""Exact check for a family of cyclic states with affine empty gaps.

python3 odd.py

A ring comprises nonzero hex digits and the number of zeroes immediately
following each digit. Gap and elapsed-time values are affine in two independent
integers j,h >= 0. All comparisons controlling progression check the entire
half-line, failing on an ambiguous sign or parity. This certifies one return
to the same family with j replaced by j+1.
"""
from dataclasses import dataclass
from fractions import Fraction

def require(p, note):
    if not p: raise ValueError(note)

@dataclass(frozen=True)
class Linear:
    c:int
    b:int=0
    h:int=0

    def __add__(self,other):
        other=line(other)
        return Linear(self.c+other.c,self.b+other.b,self.h+other.h)
    __radd__=__add__
    def __neg__(self):return Linear(-self.c,-self.b,-self.h)
    def __sub__(self,other):return self+(-other)
    def __rsub__(self,other):return other+(-self)
    def __mul__(self,k):
        require(isinstance(k,int),'integer multiplier')
        return Linear(self.c*k,self.b*k,self.h*k)
    __rmul__=__mul__
    def nonnegative(self):return self.c>=0 and self.b>=0 and self.h>=0
    def positive(self):return self.c>0 and self.b>=0 and self.h>=0
    def zero(self):
        require(self==ZERO or self.positive(),('varying or negative gap',self))
        return self==ZERO
    def odd(self):
        require(self.b%2==0 and self.h%2==0,('variable parity',self))
        return self.c%2
    def next(self):return Linear(self.c+self.b,self.b,self.h)
    def __str__(self):return str(self.c)+(f'{self.b:+d}j' if self.b else '')+(f'{self.h:+d}h' if self.h else '')

def line(x):return x if isinstance(x,Linear) else Linear(x)
ZERO=Linear(0)

def rotations(r):
    for i in range(len(r)):
        yield r[i:]+r[:i]

def encode(word):
    w=word.upper()
    for v in rotations(w):
        if v[0]!='0':break
    else:raise ValueError('zero-only state has no occupied sites')
    out=[]
    for x in v:
        if x=='0':out[-1]=(out[-1][0],out[-1][1]+1)
        else:out.append((int(x,16),ZERO))
    return out

def show(r):return ' '.join(f'{x:X}[{g}]' for x,g in r)
def length(r):return sum((g+1 for x,g in r),ZERO)
def A(m):return (m&1)+((m&4)>>1)
def B(m):return ((m&2)>>1)+((m&8)>>2)
def pack(a,b):return (a&1)+2*(b&1)+2*(a&2)+4*(b&2)

def local(r,reverse):
    v=[]
    for x,g in r:
        a,b=A(x),B(x)
        p=((0,3,1,2) if reverse else (0,2,3,1)) if a and b else (0,2,1,3)
        v.append((pack(p[a],p[b]),g))
    return v

def interchange(r):
    pairs={(1,2):3,(8,4):12}
    split={3:(1,2),12:(8,4)}
    if (r[-1][0],r[0][0]) in pairs and r[-1][1].zero():r=r[-1:]+r[:-1]
    v=[]
    i=0
    while i<len(r):
        x,g=r[i]
        if x in split:
            a,b=split[x]; v.extend([(a,ZERO),(b,g)])
        elif i+1<len(r) and (x,r[i+1][0]) in pairs and g.zero():
            i+=1
            v.append((pairs[x,r[i][0]],r[i][1]))
        else:v.append((x,g))
        i+=1
    return v

def shift(r,reverse):
    # Split each occupied digit into moving ports in order of signed velocity,
    # so the cyclic distances after the update are nonnegative.
    ports=[]
    for x,g in r:
        ps=[]
        if A(x):ps.append(((1 if reverse else -1),x&5))
        if B(x):ps.append((0,x&10))
        ps.sort()
        for k,(speed,m) in enumerate(ps):
            ports.append((speed,m,ZERO if k+1<len(ps) else g+1))
    new=[]
    for i,(v,m,d) in enumerate(ports):
        distance=d+ports[(i+1)%len(ports)][0]-v
        new.append((m,distance))
    # Choose a seam across a strictly positive distance. Fuse zero-distance
    # neighbours using disjoint port masks.
    for w in rotations(new):
        if w[-1][1].positive():break
    else:raise ValueError('no seam')
    fused=[]
    m=0
    for port,d in w:
        require(not ((A(m) and A(port)) or (B(m) and B(port))), 'port conflict')
        m|=port
        if not d.zero():
            fused.append((m,d-1))
            m=0
    require(m==0 and length(fused)==length(r),'shift consistency')
    return fused

def step(r,reverse):
    if reverse:return interchange(shift(local(r,True),True))
    return local(shift(interchange(r),False),False)

def skip(r,reverse):
    # Skip only when every port has its own site, with a positive empty
    # gap between opposite species in both orders. After the skip every
    # closing gap remains >=1, so I and collisions are absent throughout.
    if any(A(m) and B(m) for m,g in r):return None
    speed=[(1 if reverse else -1) if A(m) else 0 for m,g in r]
    rate=[speed[(i+1)%len(r)]-s for i,s in enumerate(speed)]
    if any(k and g.c<1 for (m,g),k in zip(r,rate)):return None
    waits=[g-1 for (m,g),k in zip(r,rate) if k==-1]
    for wait in waits:
        if wait.positive() and all((w-wait).nonnegative() for w in waits):
            out=[(m,g+k*wait) for (m,g),k in zip(r,rate)]
            return (local(out,reverse) if wait.odd() else out),wait
    return None

def anchor(m,reverse):
    if reverse:
        return [(2,Linear(91,14)),(1,ZERO),(2,Linear(84,12)),
                (1,Linear(15,2)),(2,Linear(98,14)+2*m)],41108+550*m,Linear(12599,1680)+80*m
    return [(8,Linear(5,6)),(4,Linear(1)),(8,Linear(5,6)),
            (4,Linear(1)),(8,Linear(7,6)+2*m)],103+14*m,Linear(228,126)+14*m

def traverse(m,reverse,base):
    family,t0,dt=anchor(m,reverse)
    if base:
        r=[(2,ZERO),(3,ZERO),(3,1+2*m)]
        target=[(x,Linear(g.c,0,g.h)) for x,g in family]
        expected=t0
    else:
        r=family
        target=[(x,g.next()) for x,g in family]
        expected=dt
    e=ZERO
    ne=ns=nf=0
    for i in range(100000):
        old=length(r)
        jump=skip(r,reverse)
        if jump:
            r,k=jump
            nf+=1
        else:
            r=step(r,reverse)
            k=Linear(1)
            ns+=1
        e+=k
        require((expected-e).nonnegative(),('excess duration',e,expected))
        require(all(g.nonnegative() for x,g in r),'nonnegative gaps')
        new=length(r)
        require((new-old).b==0 and (new-old).h==0,'nonconstant increment')
        ne+=int(old!=new)
        if e==expected:
            require(target in rotations(r),('final ring',show(r),show(target)))
            return e,ns,nf,ne
    raise ValueError('too many steps')

def check_families():
    """The cases q and q+h (h>=0) partition all m>=0 in each phase."""
    for reverse,name in ((False,'forward'), (True,'reverse')):
        m=Linear(0,0,1)
        family,t0,dt=anchor(m,reverse)
        print(name,'symbolic family for m=h and j>=0')
        print('state',show(family),'length',length(family))
        print('initial arrival',t0,'return interval',dt)
        for base in (True,False):
            # A finite number of small m give different simultaneous
            # collisions. Check each singleton and then the entire tail.
            cutoff=(5 if base else 0) if reverse else 3
            cases=[Linear(q) for q in range(cutoff)]+[Linear(cutoff,0,1)]
            for case in cases:
                e,ns,nf,ne=traverse(case,reverse,base)
                print('base' if base else 'cycle','m='+str(case),
                      'elapsed',e,'ordinary steps',ns,'free steps grouped into',nf,
                      'changes',ne)
        require(length(family).b>0 and dt.b>0,'positive growth')
        print('limit for each fixed m',Fraction(length(family).b**2,dt.b))

if __name__=='__main__':
    check_families()

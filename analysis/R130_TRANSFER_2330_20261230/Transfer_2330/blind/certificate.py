"""Exact check for a family of cyclic states with affine empty gaps.

python3 certificate.py

A ring comprises nonzero hex digits and the number of zeroes immediately
following each digit. Gap and elapsed-time values are affine in a common
integer j >= 0. All comparisons controlling progression check the entire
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

    def __add__(self,other):
        other=line(other)
        return Linear(self.c+other.c,self.b+other.b)
    __radd__=__add__
    def __neg__(self):return Linear(-self.c,-self.b)
    def __sub__(self,other):return self+(-other)
    def __rsub__(self,other):return other+(-self)
    def __mul__(self,k):
        require(isinstance(k,int),'integer multiplier')
        return Linear(self.c*k,self.b*k)
    __rmul__=__mul__
    def nonnegative(self):return self.c>=0 and self.b>=0
    def positive(self):return self.c>0 and self.b>=0
    def zero(self):
        require(self==ZERO or self.positive(),('varying or negative gap',self))
        return self==ZERO
    def odd(self):
        require(self.b%2==0,('variable parity',self))
        return self.c%2
    def next(self):return Linear(self.c+self.b,self.b)
    def __str__(self):return str(self.c)+(f'{self.b:+d}j' if self.b else '')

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

def certify(word,reverse,index,period,t0,base,limit=50000):
    r=encode(word)
    count=0
    for _ in range(t0):
        before=length(r)
        r=step(r,reverse)
        count+=int(length(r)!=before)
    require(count==index,'base event index mismatch')
    family=[(m,Linear(x,y)) for m,x,y in base]
    anchor=[(m,Linear(g.c)) for m,g in family]
    require(anchor in rotations(r),'base state mismatch')
    expected=[(m,g.next()) for m,g in family]
    r=family
    elapsed=ZERO
    start=length(r)
    nskip=nstep=0
    nch=0
    changes=[]
    print('reverse' if reverse else 'forward', 'base index',index,'t0',t0)
    print('state',show(r), 'length',start)
    for _ in range(limit):
        for m,g in r:require(m!=0 and g.nonnegative(),('gap validity',m,g))
        old=length(r)
        jump=skip(r,reverse)
        if jump:
            r,dt=jump
            elapsed+=dt
            nskip+=1
        else:
            r=step(r,reverse)
            elapsed+=1
            nstep+=1
        if length(r)!=old:
            nch+=1
            changes.append((elapsed,length(r)))
            require(length(r).b==start.b,'length does not stay uniformly close to base')
            require((elapsed-(changes[-2][0] if nch>1 else ZERO)).positive(),'event order')
            print('change',nch,'dt',elapsed,'u',length(r))
        if expected in rotations(r):break
    else:raise ValueError('no return')
    require(nch==period,'unexpected event count')
    require(elapsed.positive() and elapsed.b>0 and elapsed==changes[-1][0],'return time')
    require(start.b>0,'non-increasing family length')
    print('return',show(r),'in',elapsed,'steps',nstep,'skips',nskip)
    print('state length coefficient',start.b,'quadratic time coefficient',Fraction(elapsed.b,2))
    print('limit u^2/(2t)',Fraction(start.b**2,elapsed.b))
    return index,t0,start,elapsed,changes

def forward():
    return certify('2330',False,9,4,55,[(4,1,0),(8,3,2),(4,1,0),(8,5,2),(8,3,2)])

def backward():
    return certify('2330',True,834,126,41108,[(2,91,14),(1,0,0),(2,84,12),(1,15,2),(2,98,14)])

if __name__=='__main__':
    forward()
    backward()

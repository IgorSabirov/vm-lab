"""G on 233 followed by 2m+1 zeros. Two independent, unbounded, non-negative integer parameters."""
import sys, json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'inputs'))
import induct as I
I.setlaw('G')
if not __debug__: raise RuntimeError("Run Python with assertions enabled")
class Linear:
    __slots__='a','b','c'
    def __init__(self,a,b=0,c=0):self.a,self.b,self.c=a,b,c
    def __add__(self,y):
        if isinstance(y,int):return Linear(self.a+y,self.b,self.c)
        return Linear(self.a+y.a,self.b+y.b,self.c+y.c)
    __radd__=__add__
    def __neg__(self):return Linear(-self.a,-self.b,-self.c)
    def __sub__(self,y):return self+-y
    def __rsub__(self,y):return y+-self
    def __mul__(self,x):
        assert isinstance(x,int)
        return Linear(x*self.a,x*self.b,x*self.c)
    __rmul__=__mul__
    def __repr__(self):return str((self.a,self.b,self.c))
    def __mod__(self,n):
        assert n==2 and self.b%2==self.c%2==0
        return self.a%2
    def __eq__(self,y):
        d=self-y
        if not d.a:
            assert not d.b and not d.c,d
            return True
        assert d.a*d.b>=0 and d.a*d.c>=0,d
        return False
    def __lt__(self,y):
        d=self-y
        if d.a<0:
            assert max(d.b,d.c)<=0,d
            return True
        assert min(d.b,d.c)>=0,d
        return False
def target(s,m,j):
    if s==1:
        return (28+2*m+18*j,(1,10+6*j,0,9+6*j,19+12*j),(3,3,3,3,2))
    return (264+2*m+42*j,(260+2*m+40*j,181+2*m+28*j,0,180+2*m+28*j,89+2*m+14*j),(3,2,1,1,3))
def formal(X):
    n,v,c=X
    return (Linear(0)+n,tuple(Linear(0)+i for i in v),c)
def advance(s,X,duration):
    dt=Linear(0);counts=[0]*4;cross=[0]*6;steps=0
    while dt<duration:
        n,y,c=X
        for a in range(2):
            for b in range(2,5):
                if y[a]==y[b]:
                    cross[a*3+b-2]+=not (c[a]==c[b]==(2 if s==1 else 1))
                elif (c[a]==c[b]==(2 if s==1 else 1) and I.mod(y[a]-y[b],n)==1
                    and all(y[k]!=y[a] for k in range(2,5)) and all(y[k]!=y[b] for k in range(2))):
                    cross[a*3+b-2]+=1
        u,X,change=I.tick(X,2,s)
        assert not u<1
        dt+=u
        counts=[l+r for l,r in zip(counts,change)];steps+=1
        assert steps<=10000
    assert dt==duration,(dt,duration)
    return X,counts,cross,steps
def run(s,m):
    # The first entry is pre-I, already after inverse L and inverse Q in the backward branch.
    _,x=I.start('2330',s);_,x1=I.start('233000',s)
    assert x[2]==x1[2]
    X=formal((x[0]+2*m,tuple(a+(b-a)*m for a,b in zip(x[1],x1[1])),x[2]))
    a=(163+18*m if s==1 else 31409+480*m)
    R,counts,h,e=advance(s,X,a)
    assert R==formal(target(s,m,0))
    print('entry',s,m,X,a,counts,h,e)
    j=Linear(0,0,1)
    duration=270+14*m+126*j if s==1 else 11117+80*m+1680*j
    Y=target(s,m,j)
    R,counts,h,e=advance(s,formal(Y),duration)
    assert R==formal(target(s,m,j+1))
    print('block',s,m,duration,counts,h,e)
    g=sum(counts[:2])-sum(counts[2:])
    assert g==R[0]-Y[0] and len(set(h))==1 and g*h[0]==duration.c
if __name__=='__main__':
    for s in (1,-1):
        for m in [*range(4),Linear(4,1,0)]:run(s,m)

"""Symbolic all-integer recurrence certificate for two odd gaps.
Python 3.10+, no dependencies. Run with assertions enabled.
The function tick and mod below are copied from Audit_906/induct.py.
"""
import csv
import sys
if not __debug__:
    raise RuntimeError("assertions must be enabled")
S = (0,2,1,3)
V = {1:(0,2,3,1), -1:(0,3,1,2)}

def mod(x,n):
    if x<0:x=x+n
    elif not x<n:x=x-n
    assert not x<0 and x<n
    return x
def tick(z,p,s):
    n,x,c=z;m=len(x);a=range(p);b=range(p,m)
    near=False;delay=n;co=[False]*m;acts=[]
    for i in a:
        for j in b:
            d=mod(x[i]-x[j],n)
            if d<delay:delay=d
            if d==0:co[i]=co[j]=True
            if d==0 or d==1 or d==n-1:near=True
    if not near:
        dt=delay-1
        assert not dt<1
        return dt,(n,tuple(mod(u-dt,n) if i<p else u for i,u in enumerate(x)),tuple(S[v] if dt%2 else v for v in c)),[0,0,0,0]
    # elementary I. Start with origin at B0 unless the seam is merged.
    out=1 if s==1 else 2
    offset=0;shift=[0]*m;delta=0;counts=[0,0,0,0]
    for i in a:
        for j in b:
            if c[i]!=c[j] or c[i]==3:continue
            l,r=(i,j) if c[i]==out else (j,i)
            if x[i]==x[j]:
                acts.append((l,r,1));counts[int(c[i]!=out)]+=1
            elif not co[i] and not co[j] and mod(x[r]-x[l],n)==1:
                acts.append((l,r,-1));counts[2+int(c[i]!=out)]+=1
                if x[r]==0:offset=1
    w=[mod(u+offset,n) for u in x]
    for l,r,change in acts:
        if change==1:shift[r]+=1
        else:assert w[r]==w[l]+1
        for j in range(m):
            if w[l]<w[j]:shift[j]+=change
        delta+=change
    n=n+delta
    y=[w[i]+shift[i] for i in range(m)]
    for u in y:assert not u<0 and u<n
    after=[mod(u-y[p],n) for u in y]
    xx=tuple(mod(u-1,n) if i<p else u for i,u in enumerate(after))
    sample=xx if s==1 else after
    hit=[False]*m
    for i in a:
        for j in b:
            if sample[i]==sample[j]:hit[i]=hit[j]=True
    cc=tuple((V[s] if hit[i] else S)[v] for i,v in enumerate(c))
    return 1,(n,xx,cc),counts

class Branch(Exception):pass
class Aff:
    def __init__(self,a,b=0,c=0): self.v=(a,b,c)
    def __neg__(self):return Aff(*(-x for x in self.v))
    def __add__(self,z):
        if not isinstance(z,Aff):z=Aff(z)
        return Aff(*(x+y for x,y in zip(self.v,z.v)))
    __radd__=__add__
    def __sub__(self,z):return self+-z
    def __rsub__(self,z):return -self+z
    def __gt__(self,z): return (z-self)<0
    def __lt__(self,z):
        a,b,c=(self-z).v
        if a<0 and max(b,c)<=0:return True
        if a>=0 and min(b,c)>=0:return False
        raise Branch((self-z).v)
    def __eq__(self,z):
        a,b,c=(self-z).v
        if a==b==c==0:return True
        if (a>0 and min(b,c)>=0) or (a<0 and max(b,c)<=0):return False
        raise Branch((self-z).v)
    def __mod__(self,m):
        assert m==2 and self.v[1]%2==self.v[2]%2==0
        return self.v[0]%2
    def __repr__(self):return repr(self.v)

def state(d,r):
    # Pre-I in the inverse direction. Oriented x coordinates relative to B0.
    return d+d+r+r+1,(0,d+d,0,d+d),(2,2,2,2)

def regular(a,b):
    # Original W(a,b), hence the pre-I forward state.
    return a+b,(0,a,0,a),(1,1,1,1)

def equal(h):
    # Pre-I in the inverse direction, with h = 2+4j.
    return h+h,(h,0,0,h),(1,1,1,1)

def valid(x):
    n,y,c=x
    assert 0<n and len(c)==4 and all(1<=j<=3 for j in c)
    assert y[2]==0 and y[0]!=y[1] and y[2]!=y[3]
    for u in y:
        assert not u<0 and u<n

def triple(x):
    return ':'.join(map(str,x.v))
def check(name,d,r,sgn,x,target,duration,counts):
    valid(x)
    dt=Aff(0)
    actual=[0,0,0,0]
    for i in range(120):
        delta,x,change=tick(x,2,sgn)
        valid(x)
        assert 0<delta
        actual=[a+b for a,b in zip(actual,change)]
        dt+=delta
        if dt.v==duration.v:
            assert x==target,(d,r,x,target)
            assert actual==counts,(actual,counts)
            writer.writerow([name,triple(d),triple(r),triple(dt),i+1,*actual])
            return
    raise RuntimeError((d,r,dt,duration))

def ranges(start,stop,var):
    # Enumerate exact constants start,...,stop-1, then the entire unbounded ray.
    return [Aff(i) for i in range(start,stop)]+[Aff(stop,1-var,var)]

def backward():
    for d in ranges(1,6,0):
        n=d+d+2
        x=n,(n-1,n-2,0,n-1),(3,3,3,3)
        check("minus_start",d,Aff(0),-1,x,state(d,0),d+d+1,[0,0,1,0])
        check("minus_first",d,Aff(0),-1,state(d,0),state(d,1),
              sum([d+1]*16)-d-d,[7,7,5,7])
    for j in (0,1):
        for h in ranges(1,3,0):
            for z in ranges(j,4,1):
                d,r=(h+z,h) if j==0 else (h,h+z)
                check("minus",d,r,-1,state(d,r),state(d,r+1),
                      sum([d+r+1]*16),[8,8,7,7])
    x=Aff(2),(1,0,0,1),(3,3,3,3)
    check("equal_start",Aff(0),Aff(0),-1,x,equal(Aff(2)),Aff(2),[2,0,0,0])
    for j in ranges(0,2,0):
        h=sum([j]*4)+2
        check("equal",Aff(0),j,-1,equal(h),equal(h+4),h+h+6,[4,4,0,0])

def forward():
    for p in ranges(0,3,0):
        for d in ranges(0,4,1):
            a=p+p+1
            b=a+d+d
            check("plus",a,b,1,regular(a,b),regular(a+2,b+2),a+b+3,[2,2,0,0])

if __name__=="__main__":
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(['stage','d_or_a','r_or_b','duration','compressed_steps','split_out','split_in','merge_out','merge_in'])
    backward()
    forward()

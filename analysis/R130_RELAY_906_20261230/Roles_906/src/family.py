"""Piecewise-affine, unbounded 3-parameter check of I,Q,L and all pulses.
Each variable ranges over every nonnegative integer. A comparison that is
not valid on the entire current cone splits the domain and is rechecked.
"""
from confirm import *
from itertools import product
class Split(Exception):pass
class Lin:
    __slots__=('v',)
    def __init__(self,*v):self.v=tuple(v)+(0,)*(4-len(v))
    def __add__(self,o):return Lin(*[x+y for x,y in zip(self.v,lin(o).v)])
    __radd__=__add__
    def __neg__(self):return Lin(*[-x for x in self.v])
    def __sub__(self,o):return self+(-o)
    def __rsub__(self,o):return -self+o
    def __mul__(self,i):
        assert isinstance(i,int)
        return Lin(*(v*i for v in self.v))
    __rmul__=__mul__
    def __mod__(self,m):
        assert m==2 and all(v%2==0 for v in self.v[1:])
        return self.v[0]%2
    def __eq__(self,o):
        q,*d=(self-o).v
        if not any(d):return not q
        if q and all(q*i>=0 for i in d):return False
        raise Split((q,*d))
    def __lt__(self,o):
        q,*d=(self-o).v
        if q<0 and all(i<=0 for i in d):return True
        if q>=0 and all(i>=0 for i in d):return False
        raise Split((q,*d))
    def __repr__(self):return str(self.v)
def lin(z):return z if isinstance(z,Lin)else Lin(z)
def family(x,y,k):
    n=x+y+5+2*k
    return n,(x+1,lin(1),x+2,lin(0),n-y,n-y-1),(1,2,1,2,1,1)
def trial(x,y,k):
    z=family(x,y,k);t=lin(0);T=x+y+7+2*k
    I=[];E=[];steps=0;reads=[];As=[];Bs=[]
    while t<T:
        steps+=1
        assert steps<75
        ep,ip=instantaneous(z,-1)
        n,P,co=z
        # Reverse coordinates are reflected, with origin at B_V.
        # The order is A_M,V,U; B_V,M,U. During a skipped stretch
        # all relative positions within each stream are constant.
        m,v,u,b,h,l=P
        gap=lambda x,y:mod(x-y,n)
        assert gap(u,m)==1 and gap(h,l)==1
        assert not gap(v,u)<2 and not gap(l,b)<2
        if t==x+2:
            assert gap(m,b)==0 and co[0]==2 and co[3]==1 and co[2]==2
            assert gap(m,v)==x+1 and gap(m,h)==y+1 and gap(m,l)==y+2
        if t==y+3:
            assert gap(v,l)==0 and co[1]==3 and co[5]==1 and co[4]==1
            assert gap(m,v)==x+1 and gap(u,v)==x+2 and gap(b,v)==y+2
        if t==x+y+2:
            assert gap(m,h)==gap(h,l)==gap(u,m)==1
            assert gap(m,v)==x+1 and gap(b,m)==y
            assert co==(1,3 if x==1 else 1,1 if y==1 else 3,3 if y==1 else 1,1,1 if x==1 else 3)
        # The inverse contact sends 3 on to U. A free flight fixes 3.
        assert (co[2]==3)==(not t<x+4 and t<x+y+4)
        assert (co[5]==3)==(not t<y+4 and t<x+y+4)
        # These tests check the regime after the V twin. Read the *other* V endpoint when
        # one endpoint participates in its next role collision (13/31).
        for i,j,a,b in ep:
            if (i,j)==(2,0):reads.append(('A',t,co[1]))
            if (i,j)==(1,2):reads.append(('B',t,co[3]))
        dt,z,c=tick(z,3,-1)
        if co[1]==3:assert dt==1;As.append(t)
        if co[3]==3:assert dt==1;Bs.append(t)
        assert sum(c)==len(ip)
        E.extend((i,j,a,b,t)for i,j,a,b in ep)
        I.extend((i,j,m,t)for i,j,m in ip)
        t+=dt
    assert t==T and z==family(x,y,k+1)
    f=x+y+2
    # In the input word, A roles in cyclic order M,V,U and B roles V,M,U.
    assert sorted(I)==[(0,1,'12',f),(1,0,'3',1),(1,0,'C',2),(2,2,'C',f+2)]
    times=[[x+2,f,f+1],[2,y+2,y+3],[x+3,f+1,f+2]]
    cols=[[21,11,33],[22,12,31],[13,33,22]]
    assert sorted(E)==[(i,j,cols[i][j]//10,cols[i][j]%10,lin(times[i][j]))for i,j in product(range(3),repeat=2)]
    assert As==[y+3]and Bs==[x+3]
    ca=1 if y<x else 2 if x<y else 3
    cb=1 if x<y else 2 if y<x else 3
    assert sorted(reads)==[('A',x+3,ca),('B',y+3,cb)]
    return steps
def runs():
    result=[]
    def rec(o,r,g,depth):
        u,v,k=[Lin(a,*(2*int(i==j and not g[i])for j in range(3)))for i,a in enumerate(r)]
        k=Lin(*(v0//2 for v0 in k.v))
        x,y=(u+1,u+1+v)if o==1 else (u+3+v,u+1)
        try:
            steps=trial(x,y,k)
            result.append([o,*r,*map(int,g),steps])
        except Split as exc:
            c,*d=exc.args[0]
            if depth>19 or min(d)<0<max(d):raise ValueError(o,r,g,exc)
            i=next(i for i,z in enumerate(d)if z)
            m=list(g);m[i]=True;rec(o,r,tuple(m),depth+1)
            a=list(r);a[i]+=2;rec(o,tuple(a),g,depth+1)
    for s in (1,-1):rec(s,(0,0,0),(False,False,False),0)
    write('cones','order u2 v2 k2 fixed_u fixed_v fixed_k steps',result)
    print('verified domains, maximum transitions',len(result),max(r[-1]for r in result))
def W(x,y,k):return '4'+'0'*(x-1)+'102'+'0'*(y-1)+'88'+'0'*(2*k)+'4'
if __name__=='__main__':runs()

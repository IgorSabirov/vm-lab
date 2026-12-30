"""Event-only calculation, no spatial evolution after the given time slice.
State on one carrier: two bits [previous E colour 3, current E colour 3]
in the chronological (+) order. Equivalent to 1->10, 2->00, 3->01.
"""
from typing import NamedTuple
from itertools import count
ZERO=(0,0)
def code(c):
    assert c in (1,2,3)
    return int(c==1),int(c==3)
def color(q):
    a,b=q
    assert a*b==0
    return 2-a+b
def free(q):
    a,b=q
    return 1-a-b,b
def move(q,r,s):
    assert r>0
    a,b=q
    if s==1:
        return b,(1-b)*(a^(r&1))
    return (1-a)*(b^(r&1)),a
class E(NamedTuple):
    t:int
    a:tuple
    b:tuple
def initial(w,s):
    # Convert the given full slice only once to the convention at the first I.
    n=len(w);u=[];v=[]
    for k,digit in enumerate(w):
        m=int(digit,16)
        x=m%2+2*((m//4)%2);y=(m//2)%2+2*(m//8)
        for f,d,k1 in ((u,x,k+(s<0)),(v,y,k)):
            if d:
                h=code(d)
                if s<0:h=move(h,1,-1) if x*y else free(h)
                f.append(((s*k1)%n,h))
    assert u and v and s in (1,-1)
    return u,v

def reshape(out,s,isolated):
    if out.a!=out.b:return 0
    a,b=out.a
    if s==1:return a-(1-a-b)*isolated
    return 1-a-b-b*isolated

def forecast(w,s,turns):
    """Yield dictionaries for successive full lists of pair occurrences.
    A row is a lifted crossing. d = initial distance + k*N strictly orders its dependencies.
    No input clocks, no colour measurements, no assumed dynamics of the size.
    """
    n=len(w);A,B=initial(w,s);p=len(A);q=len(B)
    ap={x for x,g in A};bp={x for x,g in B}
    # A',B' immediately before A,B in the respective encounter orders
    gen=[]
    for i,(x,aa) in enumerate(A):
        i0=(i-s)%p;xx,a0=A[i0];dx=(x-xx)%n or n
        for j,(y,bb) in enumerate(B):
            j0=(j+s)%q;yy,b0=B[j0];dy=(yy-y)%n or n
            m=int(xx not in bp and yy not in ap and color(a0)==color(b0)==(1 if s>0 else 2))
            gen.append(((x-y)%n,i,j,aa,bb,i0,j0,dx,dy,m))
    gen.sort()
    def endpoint(prev,side,t,first):
        if prev:return move(prev[side],t-prev.t,s)
        assert t>=0
        if s==1:return move(first,t,s) if t else first
        return free(first) if t%2 else first
    last={};older={}
    for k in range(turns):
        here={}
        for d0,i,j,aa,bb,i0,j0,dx,dy,m in gen:
            d=d0+n*k
            def lookup(a,b,D):return (here if D>=n*k else last if D>=n*(k-1) else older)[a,b][0] if D>=0 else None
            u=lookup(i,j0,d-dy)
            v=lookup(i0,j,d-dx)
            e=lookup(i0,j0,d-dx-dy)
            R=0
            if e:
                R=reshape(e,s,min(u.t,v.t)>e.t+1)
                base=u.t+v.t-e.t+R
            elif u and v:
                free_gap=dx+dy-d
                base=u.t+v.t+free_gap-int(free_gap==1 and m)
            elif u:base=u.t+dy
            elif v:base=v.t+dx
            else:base=d
            ta=u.t if u else -1;tb=v.t if v else -1
            assert base>max(ta,tb)
            a=endpoint(u,1,base,aa);b=endpoint(v,2,base,bb)
            # trial coincidence: both 2 (+) or both 1 (-) cause a delay.
            # The opposite trial state, with an extra free tick, means a hidden merger.
            plus=(ZERO if s==1 else (1,0))
            minus=((0,1)if s==1 else ZERO)
            H=int(a==b==plus)-int(a==b==minus and base>max(ta,tb)+1)
            t=base+H
            assert t>max(ta,tb)
            A1=endpoint(u,1,t,aa);B1=endpoint(v,2,t,bb)
            # Exact meaning of the event, useful as a consistency test only
            if s>0:h=int(A1==B1==(0,1) and t>max(ta,tb)+1)-int(A1==B1==ZERO)
            else:h=int(A1==B1==ZERO and t>max(ta,tb)+1)-int(A1==B1==(1,0))
            assert h==H
            here[i,j]=(E(t,A1,B1),base,a,b,H,R,ta,tb,e,u,v)
        yield here
        older,last=last,here

def records(w,s,turns):
    for k,r in enumerate(forecast(w,s,turns)):
        for (i,j),(e,base,a,b,H,R,ta,tb,prev,u,v) in r.items():
            yield (e.t,i,j,k,color(e.a),color(e.b),base,color(a),color(b),H,R,ta,tb,prev.t if prev else -1)

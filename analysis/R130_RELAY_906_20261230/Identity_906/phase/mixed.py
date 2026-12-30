"""Repeat synchronization on 7BC for projections of D / E02 / Y2."""
from phases import *
import phases
original=phases.mask
def columns(z,p,s):
    n,x,c=z
    e=(original(z,p,s)>>2)&1
    y=(c[2]//2) * int(any(x[j]==x[2] and c[j]%2 for j in range(3,6)))
    du,zn,changes=induct.tick(z,p,s)
    d=s*(sum(changes[:2])-sum(changes[2:]))
    return 4*(d if d>=0 else 7+d)+2*e+y
def mixed_collect(s):
    prefix=[];entries=[];p,z=induct.start(word,s);t=0
    while t<anchors[s]:
        tcol=columns(z,p,s)
        if tcol:prefix.append((t,tcol))
        dt,z,_=induct.tick(z,p,s);t+=dt
    _,_,d,v,cert,start=bank[s]
    assert z==start
    n,x,c=z
    Y=(induct.Aff(n,cert['delta_L']),tuple(induct.Aff(k,h)for k,h in zip(x,cert['delta_x'])),c)
    dt=induct.Aff(0)
    for _ in range(sizes[s]):
        f=columns(Y,p,s)
        if f:entries.append((dt.a,dt.b,f))
        u,Y,_=induct.tick(Y,p,s);dt+=u
    return prefix,entries,d,v,cert,start
def test():
    for s in (1,-1):bank[s]=mixed_collect(s)
    body=[]
    for bits,label in [(28,'D'),(2,'E02'),(1,'Y2'),(30,'DE02'),(29,'DY2'),(3,'E02Y2'),(31,'DE02Y2')]:
        tr=Trace(bits);h,(u,v)=tr.minimum()
        body.append([label,h,tr.event(u)[0],tr.event(v)[0],*tr.word(u,h-1)])
        if bits==2:assert h==4
        for s in (-1,1):
            for t in (-10**12,-100,0,100,10**12):
                b=samples_at(tr,t,s,h);assert decode(tr,b,s)==(t,s)
    for s in (-1,1):
        tr=Trace(31)
        z=dense.parse(word)
        i=0 if s==1 else -1
        for k in range(2500):
            y,u=dense.step(z,s)
            d=s*(len(u)-len(z))
            bit=(dense_events(y,s)>>2)&1
            loc=any(m&6==6 and a==2 for m,a,b in (z if s==1 else u))
            m=(d%7)*4+bit*2+int(loc)
            tt,ll=tr.event(i)
            if m:assert (tt,ll)==(k if s==1 else -1-k,m);i+=s
            else:assert tt>k if s==1 else tt<-1-k
            z=u
    rows('mixed','channels h_known first_a first_b masks_h_minus_1 gaps_h_minus_1',body)
if __name__=='__main__':test()

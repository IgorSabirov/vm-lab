#!/usr/bin/env python3
"""Independent ordered-site dynamics and integer proof for all k>=0, compared to legacy tick."""
import csv,sys
from pathlib import Path
from fractions import Fraction
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE.parent/'source'))
import induct as src
src.setlaw('G')
ALL=range(12)
def color(c,hit,s):
    return 1+(c-1+s)%3 if hit else (3-c if c<3 else 3)
def start(w,s):
    ab=[[],[]]
    for i,v in enumerate(w):
        for j in (0,1):
            m=int(v,16)>>j
            c=(m&1)+2*((m>>2)&1)
            if c:ab[j].append((s*i,c))
    x,co=zip(*(ab[0]+ab[1]));n=len(w)
    if s<0:
        co=tuple(color(c,x.count(x[j])==2,s) for j,c in enumerate(co))
    return n,tuple((v-x[6]-(s<0 and j<6))%n for j,v in enumerate(x)),co
def tape(n,x):
    d={}
    for i,u in enumerate(x):d.setdefault(u,[]).append(i)
    return d
def gap(n,x):
    d=tape(n,x);y=sorted(d)
    return tuple(tuple(d[u]) for u in y),tuple(b-a for a,b in zip(y,y[1:]+[n]))
def step(q,s):
    n,x,c=q
    dist=[(u-v)%n for u in x[:6] for v in x[6:]]
    if min(dist)>=2 and max(dist)<=n-2:
        dt=min(dist)-1
        z=(n,tuple((x[i]-dt)%n if i<6 else x[i] for i in ALL),
           tuple(color(e,False,s) for e in c) if dt%2 else c)
        return z,dt,'free',(),x
    d=tape(n,x)
    first=1 if s>0 else 2
    cut=set()
    for u,tags in d.items():
        more=d.get((u+1)%n,())
        if len(tags)==len(more)==1:
            i=tags[0];j=more[0]
            if (i<6)!=(j<6) and c[i]==c[j]==(first if i<6 else 3-first):cut.add(u)
    # Rotate so that a merged pair never crosses the seam.
    origin=n-1 if n-1 in cut else 0
    out=[None]*12;change=0;actions=[]
    for u in sorted(d,key=lambda v:(v-origin)%n):
        if (u-1)%n in cut:continue
        tags=d[u];p=(u-origin)%n+change
        if u in cut:
            i=tags[0];j=d[(u+1)%n][0]
            out[i]=out[j]=p;change-=1;actions.append('m%d/%d'%(i,j))
        elif len(tags)==2 and c[tags[0]]==c[tags[1]]!=3:
            i,j=tags
            if c[i]!=first:i,j=j,i
            out[i]=p;out[j]=p+1;change+=1;actions.append('s%d/%d'%(i,j))
        else:
            for i in tags:out[i]=p
    m=n+change;post=tuple((u-out[6])%m for u in out)
    pos=tuple((u-int(i<6))%m for i,u in enumerate(post))
    current=post if s<0 else pos
    hits=tuple(i for i,u in enumerate(current) if current.count(u)==2)
    col=tuple(color(c[i],i in hits,s) for i in ALL)
    return (m,pos,col),1,' '.join(actions) or '-',hits,post
def checked(x,s):
    y,d,a,h,b=step(x,s)
    dt,q,_=src.tick(x,6,s)
    assert (d,y)==(dt,q)
    return y,d,a,h,b
def dif(a,b):return tuple(v-u for u,v in zip(a,b))
def ordered(n,x,m,y):
    assert x[6]==y[6]==0
    for N,X in ((n,x),(m,y)):
        assert all(0<=v<N for v in X) and len(set(X[:6]))==len(set(X[6:]))==6
    i,g=gap(n,x);j,h=gap(m,y)
    assert i==j and min(g)>0 and min(dif(g,h))>=0
    return g,dif(g,h)
def f(a):return ' '.join(map(str,a))
def checkrow(row,steps,example):
    w=row[0];s,anchor,t0,n0,r,dn,da,db=map(int,row[1:9])
    x=start(w,s)
    assert x==src.start(w,s)[1]
    t=0
    for _ in range(anchor):
        x,d,*_=checked(x,s);t+=d
    assert (t,x[0])==(t0,n0)
    y=x
    for _ in range(r):y=step(y,s)[0]
    x0,y0=x,y
    assert y0[0]-x0[0]==dn>0 and x0[2]==y0[2]
    dX=dif(x0[1],y0[1]);dt=ds=0;skips=0
    for j in range(r):
        n,X,c=x;m,Y,b=y
        assert c==b and m-n==dn
        g,dg=ordered(n,X,m,Y)
        xx,u,ac,hit,post=checked(x,s);yy,v,aa,hh,other=checked(y,s)
        assert (ac,hit)==(aa,hh) and v>=u>=1
        assert xx[2]==yy[2] and yy[0]-xx[0]==dn
        if ac=='free':
            skips+=1
            assert (v-u)%2==0
            for i in range(6):
                for l in range(6,12):
                    p=(X[i]-X[l])%n;q=(Y[i]-Y[l])%m
                    assert 2<=p<=n-2 and p>=u+1 and 0<=v-u<=q-p<=dn
        else:
            assert v==u==1
            # The same list of merges/splits and nondecreasing gaps fix I.
            ordered(xx[0],post,yy[0],other)
        for i in range(6):
            assert (post[i]<u)==(other[i]<v)
        ordered(xx[0],xx[1],yy[0],yy[1])
        rec=[w,s,j,dt,ds,n,dn,f(X),f(dif(X,Y)),''.join(map(str,c)),f(g),f(dg),u,v-u,ac,f(hit)]
        steps.writerow(rec)
        if w=='096609D6':example.writerow(rec)
        x,y=xx,yy;dt+=u;ds+=v-u
    assert (dt,ds)==(da,db) and x==y0 and y[2]==x[2]
    assert y[0]-x[0]==dn and dif(x[1],y[1])==dX
    assert str(Fraction(dn**2,ds))==row[9]
    return row+[f(x0[1]),f(dX),''.join(map(str,x0[2])),skips,anchor+2*r]
def main(dest):
    dest.mkdir(exist_ok=True,parents=True)
    with (BASE/'reference.csv').open() as source,(dest/'steps.csv').open('w') as a,(dest/'summary.csv').open('w') as b,(dest/'ladder.csv').open('w') as c:
        steps,summary,example=(csv.writer(file,lineterminator='\n') for file in (a,b,c))
        table=csv.reader(source)
        summary.writerow(next(table)+['positions','delta_positions','colors','free_blocks','compared_to_source'])
        for out in (steps,example):out.writerow('word sign j time slope L dL positions dx colors gaps dgap dt ddt events hit'.split())
        for row in table:
            out=checkrow(row,steps,example);summary.writerow(out);print(out,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires asserts')
    main(Path(sys.argv[1]) if len(sys.argv)>1 else BASE)

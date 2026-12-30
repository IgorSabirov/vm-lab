from collections import Counter
import csv
import induct,dense,clock
from pathlib import Path
induct.setlaw('G')
def events(z,s):
    N,X,C=z
    for i in range(3):
        for jj in range(3,6):
            hit=X[i]==X[jj] and not C[i]==C[jj]==(2 if s>0 else 1)
            merger=C[i]==C[jj]==(2 if s>0 else 1) and induct.mod(X[i]-X[jj],N)==1 and X[i]not in X[3:] and X[jj]not in X[:3]
            if hit or merger:yield i,jj,C[i],C[jj]
def collect(r):
    w,s=r['word'],int(r['sign']);anchor=int(r['anchor']);h=int(r['steps'])
    p,x=induct.start(w,s);t=0;pre=[]
    while t<anchor:
        pre.extend((t,*e)for e in events(x,s));u,x,_=induct.tick(x,p,s);t+=u
    assert t==anchor
    y=x
    for _ in range(h):_,y,_=induct.tick(y,p,s)
    b=induct.prove(x,y,h,p,s)
    assert (int(r['tau']),int(r['beta']),int(r['g']),r['kappa'])==(b['duration0'],b['duration_slope'],b['delta_L'],b['kappa'])
    n,X,C=x
    f=induct.Aff(n,b['delta_L']),tuple(induct.Aff(i,j)for i,j in zip(X,b['delta_x'])),C
    t=induct.Aff(anchor)
    blk=[]
    for _ in range(h):
        blk.extend((t.a,t.b,*e)for e in events(f,s));u,f,_=induct.tick(f,p,s);t+=u
    tau=b['duration0'];v=b['duration_slope']
    assert len(blk)==9*b['passages_per_pair']
    rows=[]
    for k in range(2):
        rows+=[(a+k*dt+k*tau,*e) for a,dt,*e in blk]
    return pre,rows,b,blk
def lines(rows,q):
    return [(a, u-3,x,y) if q==i else (a,i,y,x)for a,i,u,x,y in rows if q in (i,u)]
def slips(rows,s):
    for (t,i,x,y),(v,j,w,z) in zip(rows,rows[1:]):
        d=v-t
        assert d>0
        shift=(x+s-1)%3+1
        actual=shift if d%2 else 4-x
        assert actual==w,(t,i,x,y,v,j,w,z,d,s)
        yield int(actual!=shift)
def write(n,head,rows):
    with open(n+'.csv','w') as f:
        t=csv.writer(f,lineterminator='\n');t.writerow(head.split());t.writerows(rows)

"""Check every provisional colour table. Direct I stages, affine induction, independent E recursion."""
from aliases import *
import induct
from induct import Aff,mod,tick
induct.setlaw('G')
assert __debug__
def canon(z):
    k=next(i for i,(_,a,b) in enumerate(z) if a==0)
    return tuple(z[k:]+z[:k])
def write(n,heads,data):
    with open('out/'+n+'.csv','w') as f:
        c=csv.writer(f,lineterminator='\n');c.writerow(heads.split());c.writerows(data)
def dense_data(w,s,h):
    z=dense.parse(w); E=[]; I=[];period=0;orig=canon(z)
    for t in range(h):
        y,v=dense.step(z,s)
        assert canon(dense.step(v,-s)[1])==canon(z)
        for i,j,*_ in marks(y,s):
            m=next((m for m,a,b in y if (a,b)==(i,j)),3 if s<0 else 12)
            a,b=verify.decode(m)
            E.append((t,i,j,a,b))
        for k,(m,i,j)in enumerate(y):
            v2,i2,j2=y[(k+1)%len(y)]
            if m in (3,12): I.append((t,i,j,'3' if m==3 else 'C'))
            if (m,v2)==(1,2): I.append((t,i,j2,'12'))
            if (m,v2)==(8,4): I.append((t,i2,j,'84'))
        if not period and canon(v)==orig:period=t+1
        z=v
    return E,sorted(I),period,len(z)
def coded(table):
    return ''.join(format(4*x+y,'X')for (i,j),(x,y)in sorted(table.items()))
def firstlast(E,first=False):
    d={}
    for t,i,j,x,y in E:
        if not first or (i,j)not in d:d[i,j]=x,y
    return d
def isfull(d):
    return len(d)==9 and all(len({d[i,j][0]for j in range(3)})==len({d[j,i][1]for j in range(3)})==3 for i in range(3))
def instantaneous(z,s):
    n,X,C=z;E=[];I=[]
    for i in range(3):
        for u in range(3,6):
            j=u-3;a,b=C[i],C[u]
            if X[i]==X[u]:
                if a==b and a!=3:I.append((i,j,'3'if a==1 else 'C'))
                if not a==b==(2 if s>0 else 1): E.append((i,j,a,b))
            elif a==b and a!=3:
                l,r=(i,u)if a==(1 if s>0 else 2)else (u,i)
                if mod(X[r]-X[l],n)==1 and X[i]not in X[3:] and X[u]not in X[:3]:
                    I.append((i,j,'12'if a==1 else '84'))
                    if a==(2 if s>0 else 1):E.append((i,j,a,b))
    return E,I
def body(r):
    s=r['sign'];n,x,c=r['state'];A=r['anchor'];g=r['delta_L'];dx=r['delta_x']
    def family(a):return Aff(n+a*g,g),tuple(Aff(i+a*v,v)for i,v in zip(x,dx)),c
    f=family(0);t=Aff(A);E=[];I=[]
    for _ in range(r['period_blocks']):
        es,act=instantaneous(f,s)
        E.extend((t.a,t.b,*e)for e in es);I.extend((t.a,t.b,*e)for e in act)
        u,f,counts=tick(f,3,s)
        assert sum(counts)==len(act)
        t+=u
    assert f==family(1) and t==Aff(A+r['duration0'],r['duration_slope'])
    assert all(v==r['passages_per_pair'] for v in Counter((i,j)for t,b,i,j,x,y in E).values())
    return E,I
def at(r,B,k):
    return [(a+b*k+k*r['duration0']+r['duration_slope']*k*(k-1)//2,*args) for a,b,*args in B]

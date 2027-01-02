"""Finite integer certificate. Analytic extension is documented in SECTORS.md."""
import csv
from pathlib import Path
from collections import Counter
p=Path(__file__).resolve().parent.parent
def matrix(t,n,r):
    P={2:'compare_finite',3:'third_by_count'}[t]
    with (p/P/('N%d_r%d.csv'%(n,r))).open() as f:
        rows=list(csv.reader(f))
    assert len(rows)==n+2 and all(len(row)==n+2 for row in rows)
    return {(i,j):int(v) for i,row in enumerate(rows[1:]) for j,v in enumerate(row[1:])}
def shift(m,r):
    g=Counter()
    for (i,j),v in m.items():
        for h,k,b in [(0,0,1),(1,0,3),(0,1,3),(1,1,9)]:
            g[i+h,j+k]+=r*b*v
    return g
def overlay(u,v,r):
    d=shift(v,r)
    return {k:x-d[k] for k,x in u.items() if x!=d[k]}
def expected_sign(t,n,r,i,j):
    if i*j==0:
        return 0
    if r==16:
        return 1
    if (t,n) in ((2,2),(3,3)):
        return -1 if (i,j)==(1,1) else 1
    if (t,n)==(3,2):
        return 1
    if (t,n)==(3,4):
        return -1 if (i,j) in ((1,2),(2,1)) else 1
    return int(i+j>=4)

D={2:1090389204225,3:18652197646934510625}
for t in (2,3):
    for r in (16,1):
        for n in range(2,7 if t==2 else 12):
            m=matrix(t,n,r)
            assert all(m[i,j]==m[j,i] for i,j in m)
            for (i,j),v in m.items():
                assert (v>0)-(v<0)==expected_sign(t,n,r,i,j), (t,n,r,i,j,v)
            if (t,n,r)==(2,2,1):
                assert m[1,1]==-1
            if n>=2*t-1:
                assert m[1,1]==(225*r**(n-3) if r==16 else 0)
            if n>=3*t and r==16:
                assert sum(m.values())==D[t]*256**(n-3*t)
            if n>=3*t:
                z=overlay(m,prev,r)
                if n>3*t:assert z=={}
                if n==6:assert z=={(3,3):1}
                if n==9 and r==16:
                    # Table in SECTORS.md gives Q W_8 - W_9, the opposite sign.
                    a=((64,284,288),(284,1127,864),(288,864,0))
                    assert z=={(i+3,j+3):-x for i,row in enumerate(a)
                               for j,x in enumerate(row) if x}
                    assert sum(z.values())==-4063
                if n==9 and r==1:
                    assert z=={(3,4):1,(4,3):1,(4,4):7}
                print('t',t,'r',r,'n',n,'overlay',z)
            prev=m
print('All sector signs and overlays verified.')

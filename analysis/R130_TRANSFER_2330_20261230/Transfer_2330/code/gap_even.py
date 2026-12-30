"""Post-discovery verification with the independent cyclic gaps interpreter.
This file is not part of the masked experiment. Here u and v vary independently."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'blind'))
from odd import Linear as L, ZERO, rotations, require, skip, step, length, show, line
u,v=L(0,1,0),L(0,0,1)
def anchor(sign,m,j):
    if sign==1:
        r=[(2,1),(8,2),(8,0),(1,11+2*m+2*j),(1,3+2*j)]
        a=1637+250*m; dt=718+62*m+124*j
    elif m==ZERO:
        r=[(8,6+6*j),(4,12+6*j),(10,17+12*j),(1,1),(10,20+12*j)]
        a=658; dt=1020+468*j
    else:
        r=[(8,42+30*j),(1,1),(8,48+30*j),(2,11+12*j),(4,30+2*m+18*j)]
        a=3682+112*m; dt=6270+68*m+3060*j
    return [(x,line(g)) for x,g in r],line(a),line(dt)
def prove(s,m,j=None):
    base=j is None
    m=line(m)
    if base:
        r=[(2,ZERO),(3,ZERO),(3,2*m)]
        next_r,time,_=anchor(s,m,ZERO)
    else:
        r,_,time=anchor(s,m,j)
        next_r=anchor(s,m,j+1)[0]
    steps=0;dt=ZERO;S=M=0
    while dt!=time:
        before=length(r);jump=skip(r,s<0)
        if jump:
            r,k=jump
        else:
            r=step(r,s<0)
            k=L(1)
        steps+=1
        dt+=k
        require(k.positive() and (time-dt).nonnegative() and steps<8000,'step failed')
        require(all(g.nonnegative() for x,g in r),'negative gap')
        change=length(r)-before
        require(change.b==change.h==0,'variable gain')
        S+=max(change.c,0);M-=min(change.c,0)
    require(next_r in rotations(r),('target',s,m,j,show(r),show(next_r)))
    print(s,'entry' if base else 'return',str(m),str(j),str(dt),steps,S-M)
if __name__=='__main__':
    for k in [*range(4),4+u]:prove(1,k)
    prove(1,u,v)
    for k in [*range(14),14+u]:prove(-1,k)
    prove(-1,0,v)
    # m>6j: k=m-6j=1,...,19 or k>=20.
    for k in [*range(1,20),20+u]:prove(-1,k+6*v,v)
    # 1<=m<=6j, partition by (i-1)j < m <= i*j.
    # u=m-(i-1)j-1 and v=i*j-m.
    for i in range(1,7):prove(-1,i*(1+u)+(i-1)*v,1+u+v)

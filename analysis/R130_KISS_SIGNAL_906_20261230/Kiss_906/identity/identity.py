#!/usr/bin/env python3
"""Address recurrences at the F and 84 sections, with direct microscopic checks."""
from pathlib import Path
import sys
import csv
import json
from fractions import Fraction
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"source"))
import Hybrid_906 as H

if not __debug__:
    raise SystemExit('run without -O')
L,R,J = H.left,H.right,H.join

def M(x):
    return J(R(L(x)),L(R(x)))

def E(x):
    return J(L(L(x)),L(R(L(x)))),M(M(x)),J(R(L(R(x))),R(R(x)))

def compress(a,b,c):
    return J(J(L(a),J(R(a),L(b))),J(J(R(b),L(c)),R(c)))

def contact(u):
    """Full ordered F -> F address map, read from the new active site."""
    n=len(u)
    k=n//2
    x=u[0]
    if n==1:
        a,b,c=E(x)
        return b,c,a
    y=u[k]
    if n==2:
        return M(y),J(J(R(R(y)),L(x)),J(R(x),L(L(y))))
    if n%2==0:
        a,b,c=E(y)
        return (b,c)+u[k+1:n-1]+(compress(u[-1],x,u[1]),)+u[2:k]+(a,)
    out=[M(x)]
    for i in range(n):
        a=R(R(x)) if i==0 else R(u[i])
        b=L(L(x)) if i==n-1 else L(u[i+1])
        out.extend((a,b) if i==k else (J(a,b),))
    return tuple(out)

def inverse_active(u):
    n=len(u)
    if n%2==0:
        return contact(u)[0]
    if n==3:
        return compress(u[-1],u[0],u[1])
    assert n>=5
    return J(J(R(u[-1]),L(u[0])),J(R(u[0]),L(u[1])))

def support(u):
    if u[0]=='atom':
        return {u[1]:Fraction(1)}
    if u[0]=='v':
        a,b=map(support,u[1:])
        return {j:a.get(j,0)+b.get(j,0) for j in a.keys()|b.keys()}
    return {j:x/2 for j,x in support(u[1]).items()}

def full(u):
    total={}
    for addr in u:
        for j,mass in support(addr).items():
            total[j]=total.get(j,0)+mass
    return total

def fmt(u):
    if u[0]=='atom':
        return str(u[1])
    if u[0]=='v':
        return '('+fmt(u[1])+','+fmt(u[2])+')'
    return fmt(u[1])+u[0]

def repr_ring(z,s):
    i=next(j for j,(_,m) in enumerate(z) if m==s)
    return tuple(u for u,_ in z[i:]+z[:i])

def travel(z,d,t,section):
    op=H.step if d==1 else H.undo
    for j in range(1,t+1):
        z=op(z)
        assert H.groups(z)==(1,1)
        if section=='F':
            assert (15 in H.word(z))==(j==t)
        else:
            assert 15 not in H.word(z)
    return z

def run():
    rows=[]
    def report(branch,n,d,t,z,s):
        u=repr_ring(z,s)
        assert full(u)=={i:1 for i in range(n)}
        active=[fmt(u[0])] if s==15 else [fmt(u[0]),fmt(u[1])]
        rows.append([branch,n,d*t,len(z),json.dumps(active,separators=(',',':')),
                     json.dumps({k:str(v) for k,v in sorted(support(u[0]).items())},separators=(',',':')),
                     ' '.join(map(fmt,u))])
    for n in range(1,65):
        start=H.named((15,)+(0,)*(n-1))
        u=repr_ring(start,15)
        for d in [1,-1]:
            if n==1 and d<0:
                z=H.undo(start)
                assert H.cyclic(H.word(z))==(4,8)
                report('F_to_84',n,d,1,z,8)
                continue
            t=(2*n+1 if d>0 else 2*n-3) if n%2 else 3*n
            z=travel(start,d,t,'F')
            v=repr_ring(z,15)
            if d==1:
                assert v==contact(u)
            else:
                assert v[0]==inverse_active(u)
                assert u==contact(v)
            report('F',n,d,t,z,15)
            if n%2==0:
                assert v==contact(u) and v!=u
                assert contact(v)==u
                z2=travel(z,d,t,'F')
                assert H.equal(z2,start)
                report('F_twice',n,d,2*t,z2,15)
    # Consecutive contacts in one full growth orbit. Never replace inherited names.
    z=H.named((15,))
    t=0
    for j in range(1,25):
        n=len(z)
        u=repr_ring(z,15)
        dt=2*n+1
        z=travel(z,1,dt,'F')
        t+=dt
        v=repr_ring(z,15)
        assert v==contact(u) and support(v[0])=={0:Fraction(1,2**(j+1))}
        report('F_chain',1,1,t,z,15)
    for m in range(2,65,2):
        z=H.named((8,4)+(0,)*(m-2))
        u=repr_ring(z,8)
        k=m//2
        z1=travel(z,-1,m,'84')
        assert H.cyclic(H.word(z1))==(0,)*m+(8,4)
        v=repr_ring(z1,8)
        assert v[:2]==(R(R(u[k])),L(L(u[(k+1)%m])))
        report('84',m,-1,m,z1,8)
        if m>=4:
            assert v[k+1:k+3]==u[:2]
            z2=travel(z1,-1,m+2,'84')
            assert H.cyclic(H.word(z2))==(0,)*(m+2)+(8,4)
            w=repr_ring(z2,8)
            assert w[:2]==(R(R(u[0])),L(L(u[1])))
            report('84_twice',m,-1,2*m+2,z2,8)
    with (HERE/'addresses.csv').open('w',encoding='utf8',newline='') as f:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow(['test','initial_n','t','final_n','active','first_active_support','final_ring'])
        wr.writerows(rows)
    print('identity: OK,',len(rows),'rows')

if __name__=='__main__':
    run()

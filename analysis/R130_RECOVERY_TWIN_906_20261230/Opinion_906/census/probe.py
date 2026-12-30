#!/usr/bin/env python3
"""Two independent preparations, with a single reversible perturbation each."""
from classify import dense, rot, anchor, canon, mirror, geom, table
from collections import Counter

def word(z):
    return ''.join('%X'%m for m,a,b in z)

def observe(z):
    nxt=dense.step(z,1)[1]
    assert anchor(dense.step(nxt,-1)[1])==anchor(z)
    T=set()
    E=set()
    y2=q=0
    for (m,a,b),(n,an,bn) in zip(z,rot(z,1)):
        if m==7:q=1
        if m&4 and m&2 and a==2:y2=1
        if a is not None and b is not None:
            T.add((a,b))
            if m!=12:E.add((a,b))
        if m==8 and n==4:E.add((an,b))
    w=word(z)
    masks=[m for m,a,b in z]
    Z=sum((1+a)*(1+b)*(1+c) for a,b,c in zip(masks,rot(masks,1),rot(masks,2)))%7
    pairs=lambda S:' '.join('%d%d'%p for p in sorted(S))
    e02=int((0,2)in E)
    firstb=next(b for m,a,b in z if b is not None)
    return (w,firstb,geom(w),len(nxt)-len(z),y2,e02,q,e02^q,pairs(T),pairs(E),''.join(sorted(w)),Z)

def sites(z,zeros):
    g=geom(word(z))
    return [k for k in range(len(g)) if (g*3)[k:k+2+zeros] in ('12'+'0'*zeros,'21'+'0'*zeros)]

def swap(z,zeros):
    marks=sites(z,zeros)
    assert len(marks)==1
    i=marks[0]
    j=(i+1)%len(z)
    u=z.copy()
    u[i],u[j]=z[j],z[i]
    assert sites(u,zeros)==marks and Counter(u)==Counter(z)
    return u

def signed_lengths(z,sign,steps):
    u=[len(z)]
    for h in range(steps):
        z=dense.step(z,sign)[1]
        u.append(len(z))
    return u

def act(z,zeros,H):
    s=swap(z,zeros)
    assert swap(s,zeros)==z
    traces=[signed_lengths(s,d,H) for d in [1,-1]]
    # All 9 rotations of vertex order times 9 shifts of port names.
    for r in range(len(z)):
        for A in range(3):
            for B in range(3):
                alt=[(m,None if a is None else (a+A)%3,None if b is None else (b+B)%3)
                        for m,a,b in rot(z,r)]
                hit=swap(alt,zeros)
                assert word(hit)==word(rot(s,r))
                assert traces==[signed_lengths(hit,d,H) for d in [1,-1]]
    return word(s),traces

def main():
    initial=list(map(dense.parse,['10A41800A','40A11800A']))
    z=initial
    passive=[]
    full=[]
    echoes=[]
    for t in range(9):
        obs=list(map(observe,z))
        p,q=obs
        assert p[1:-1]==q[1:-1] and p[-1]!=q[-1]
        assert canon(p[0])!=canon(q[0]) and mirror(p[0])!=canon(q[0])
        passive.extend((t,i,*o) for i,o in enumerate(obs))
        if t in (0,8):
            zeros=2 if t==0 else 1
            H=64
            (w,X),(v,Y)=[act(state,zeros,H) for state in z]
            for j,d in enumerate([1,-1]):
                h=next(i for i,(a,b) in enumerate(zip(X[j],Y[j])) if a!=b)
                assert h=={(0,1):6,(0,-1):1,(8,1):3,(8,-1):3}[t,d]
                echoes.append((t,zeros,w,v,d*h,X[j][h],Y[j][h]))
                full.extend((t,zeros,d*i,a,b) for i,(a,b) in enumerate(zip(X[j],Y[j])) if d==1 or i)
        z=[anchor(dense.step(s,1)[1]) for s in z]
        assert all((s==s0)==(t==8) for s,s0 in zip(z,initial))
    table('passive.csv','phase side word b Gamma_A0 D Y2 E02 q31 XOR T E H1_sorted Z7',passive)
    table('first.csv','phase zeros hit_left hit_right time len_left len_right',echoes)
    table('lengths.csv','phase zeros time len_left len_right',sorted(full))
    print(echoes)
if __name__=='__main__':main()

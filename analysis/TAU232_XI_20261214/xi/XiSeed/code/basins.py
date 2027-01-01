"""A6. Enumerate preimages by inverting the reversible pieces between switches."""
from pathlib import Path
import sys,csv,itertools as it,collections as cc
from fractions import Fraction
from math import comb
D=Path(sys.argv[1])
def inv(x,B):
    n=len(x)//4
    a=x[2*n:];e=x[:2*n]
    return tuple(a[2*i+(b^(i in B))] for i in range(n) for b in (0,1))+tuple(e[2*((i+1-2*b)%n)+b] for i in range(n) for b in (0,1))
def hit(x,B):
    n=len(x)//4
    return {j for j in range(n) if j not in B and x[2*j:2*j+2]==x[2*n+2*j:2*n+2*j+2][::-1] and x[2*j]!=x[2*j+1]}
def basin(n):
    h=(1,-1)*(2*n);goal=h
    for _ in range(3*n):goal=inv(goal,{0})
    Q={0,n//2}
    assert inv(goal,Q)==goal
    seeds=set()
    def starts(x,gates):
        if hit(x,set())!=gates:return
        seeds.add(x)
        for t in range(1,2*n):
            x=inv(x,set())
            if hit(x,set()):return
            seeds.add(x)
    starts(goal,Q)
    for first in Q:
        b={first};x=goal
        if hit(x,b)!=Q-b:continue
        for _ in range(4*n):
            x=inv(x,b)
            if hit(x,b):break
            starts(x,b)
    return h,seeds
def forward4():
    n=4
    def step(x,b):
        y=[0]*16
        for a,i,s in it.product((0,1),range(4),(0,1)):
            if not a:y[8+2*i+(s^int(i in b))]=x[2*i+s]
            else:y[2*((i+1-2*s)%4)+s]=x[8+2*i+s]
        return tuple(y)
    def good(x):
        B=set();seen=set()
        while (x,tuple(sorted(B))) not in seen:
            seen.add((x,tuple(sorted(B))))
            for i in range(4):
                if x[2*i]!=x[8+2*i] and x[2*i+1]!=x[9+2*i] and x[2*i]!=x[2*i+1]:B.add(i)
            if len(B)>2 or (len(B)==2 and sum(B)%2):return False
            y=step(x,B)
            if y==x:return len(B)==2 and sum(y)==0
            x=y
        return False
    h=(1,-1)*8;z=cc.Counter()
    for x in it.product((-1,1),repeat=16):
        if good(x):z[sum(i!=j for i,j in zip(h,x))]+=1
    return z
with open(D/'A6.csv','w',newline='') as f,open(D/'probability.csv','w',newline='') as g:
    w=csv.writer(f);w.writerow('n distance seeds per_final total_at_distance'.split())
    q=csv.writer(g);q.writerow('n p target_probability minimal_given_target'.split())
    for n in range(4,17,2):
        h,seeds=basin(n)
        counts=cc.Counter(sum(i!=j for i,j in zip(h,x)) for x in seeds)
        z={j:counts[j]*n for j in sorted(counts)}
        assert z[2]==n*n and all(j%2==0 for j in z)
        if n==4:assert z==forward4()
        print(n,z)
        for m in sorted(z):w.writerow([n,m,z[m],counts[m],comb(4*n,m)])
        for k in (1,5,10,25,50):
            p=Fraction(k,100)
            mass={m:v*p**m*(1-p)**(4*n-m) for m,v in z.items()}
            q.writerow([n,float(p),float(sum(mass.values())),float(mass[2]/sum(mass.values()))])

"""Probe the larger class with arbitrary partner-dependent colours.
Each port may choose its own physical direction of information transfer.
No prior restriction from clock sufficiency. Exhaust the full transfer class.
"""
from pathlib import Path
from itertools import permutations,product
from collections import defaultdict,Counter
import csv,sys
out=Path(sys.argv[1])
def A(m):return (m&1)+2*int(bool(m&4))
def B(m):return A(m>>1)
def make(i,j):return (i&1)+2*(i&2)+2*(j&1)+4*(j&2)
def he(p):return ''.join(format(x,'X')for x in p)
def generate(da,db):
    # The retained bit at the destination is fixed, the other is free.
    groups=defaultdict(list);targets=defaultdict(list)
    for m in range(16):
        a,b=A(m),B(m)
        key=(bool(a),bool(b))
        groups[key+(a>>da&1,b>>db&1)].append(m)
        targets[key+(a>>(1-da)&1,b>>(1-db)&1)].append(m)
    keys=sorted(groups);assert set(keys)==set(targets)
    for opt in product(*(permutations(targets[k]) for k in keys)):
        q=[0]*16
        for k,v in zip(keys,opt):
            assert len(v)==len(groups[k])
            for i,j in zip(groups[k],v):q[i]=j
        yield tuple(q)
def step(z,r,s):
    n=len(z);i=next(j for j,x in enumerate(z)if x&5);j=next(j for j,x in enumerate(z)if x&10)
    a,b=A(z[i]),B(z[j]);e=0
    if i==j:
        e=a!=b or a!=(2 if s==1 else 1)
        if a==b==1:i,j=0,1;n+=1
        if a==b==2:i,j=1,0;n+=1
    elif (a==b==1 and j==(i+1)%n)or(a==b==2 and i==(j+1)%n):
        e=a==(2 if s==1 else 1);i=j=0;n-=1
    y=[0]*n
    if s==1:i=(i-1)%n
    y[i]|=make(a,0);y[j]|=make(0,b)
    y=[r[m]for m in y]
    if s<0:y=[(x&10)|(y[k-1]&5) for k,x in enumerate(y)]
    return y,(a,b) if e else None
def examples(s):
    for n in range(1,5):
        for m in range(16):
            if A(m) and B(m):yield [m]+[0]*(n-1)
        if n>=2:yield ([8,4]if s==1 else [1,2])+[0]*(n-2)
def bad(p,s):
    r=p if s==1 else tuple(p.index(i) for i in range(16))
    d={};first={};fail=None
    for ini in examples(s):
        z,a=step(ini,r,s)
        if a is None:continue
        for g in (1,2,3):
            z,b=step(z,r,s)
            if b:
                for j in (0,1):
                    key=(j,g,a[j]>>1,b[j]>>1)
                    if d.setdefault(key,a[j])!=a[j] and (fail is None or g<fail[0]):
                        fail=(g,'AB'[j],first[key],he(ini),d[key],a[j],key[2],key[3])
                    first.setdefault(key,he(ini))
                break
    return fail or (0,)*8
book=defaultdict(set)
for i,j in product((1,0),repeat=2):
    for p in generate(i,j):book[p].add(str(i)+str(j))
rows=[]
for p,ds in sorted(book.items()):
    w=bad(p,1);u=bad(p,-1)
    rows.append([he(p),' '.join(sorted(ds)),*w,*u])
with open(out/'relax.csv','w')as f:
    tab=csv.writer(f,lineterminator='\n')
    tab.writerow(['code','sources']+[k+s for s in '+-' for k in 'gap port first second c1 c2 bit1 bit2'.split()])
    tab.writerows(rows)
for mode in ('11','any'):
    sel=[r for r in rows if mode=='any' or mode in r[1]]
    print(mode,len(sel))
    for g in (1,2,3):
        keep=[[r[0] for r in sel if all(r[j]==0 or r[j]>g for j in ix)]for ix in [(2,),(10,),(2,10)]]
        print(g,list(map(len,keep)),keep[-1][:4])

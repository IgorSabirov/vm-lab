#!/usr/bin/env python3
"""Independent backward C1 check, complete through size 8, arbitrary origin.

Pre-step states X_s, pre-I states Y_s = Q^{-1} X_s. Digit 1 = A, 2 = B.
Check ballistic entry, its bound and sharpness, and the full gap update.
Rotation is immaterial. Run without Python's -O.
"""
from itertools import product
from collections import Counter
import re

def advance(x):
    y=''.join(str((int(a)&1)+(int(b)&2)) for a,b in zip(x[-1:]+x[:-1],x))
    if y[-1]+y[0]=='12':
        y=y[-1:]+y[:-1]
    mergers=y.count('12')
    splits=y.count('3')
    return y.replace('3','H').replace('12','3').replace('H','12'),splits,mergers

def trial(x):
    p=sum(c in '13' for c in x)
    q=sum(c in '23' for c in x)
    r=len(x)-max(p,q)
    left=r
    prev=0
    for t in range(2+r*(r+1)//2):
        term='3' not in x and not re.search('10+2',x+x)
        gaps=[len(w) for w in re.findall(r'[13](0+)(?=[23])',x+x)]
        assert max(gaps,default=0)<=left
        y,d,m=advance(x)
        assert d>=prev and d<=min(p,q)
        left-=m
        assert left>=0
        prev=d
        if term:
            assert d>=1 and m==0
            want=''.join(c+('0' if c=='2' and (x[i+1:]+x).lstrip('0')[0]=='1' else '') for i,c in enumerate(x))
            assert want in (y+y) and len(y)==len(x)+d
            for _ in range(2):
                assert '3' not in y and not re.search('10+2',y+y)
                y,e,n=advance(y)
                assert e==d and not n
            return t,d
        x=y
    raise ValueError("no ballistic entry")

if __name__=="__main__":
    total=0
    print("L,starts,max_entry,"+",".join('slope_%d'%i for i in range(1,9)))
    for n in range(1,9):
        out=Counter(trial(''.join(z)) for z in product('0123', repeat=n) if ('3' in z or '1' in z and '2'in z))
        size=sum(out.values())
        total+=size
        assert size==(2**n-1)**2
        tmax=max(t for t,d in out)
        assert tmax==1+n*(n-1)//2==trial('3'+'0'*(n-1))[0]
        print(n,size,tmax,*(sum(v for (u,e),v in out.items() if e==d)for d in range(1,9)),sep=',')
    assert total==86368

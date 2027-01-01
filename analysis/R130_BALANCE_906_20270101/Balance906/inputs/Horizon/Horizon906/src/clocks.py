"""Minimum autonomous quotient that registers every change. CPython 3.10+."""
from itertools import product
from functools import lru_cache
from collections import Counter
import json
import rings as R

if not __debug__:
    raise RuntimeError('Assertions required')
def forward(w):
    return R.Q(R.D(w,1))

def cyclic(w):
    return min(w[i:]+w[:i] for i in range(len(w)))

def divisors(n):
    p=2
    while p*p<=n:
        if n%p==0:
            yield p
            while n%p==0:
                n//=p
        p+=1
    if n>1: yield n

@lru_cache(None)
def hit(periods):
    if not periods: return (0,())
    options=[sorted(divisors(n)) for n in periods]
    candidates=min(options,key=lambda opt:(len(opt), opt))
    answers=[]
    for p in candidates:
        cost,primes=hit(tuple(n for n in periods if n%p))
        answers.append((cost+p,tuple(sorted((p,)+primes))))
    return min(answers)

def classify(n,rot):
    identity=lambda w:w
    norm=cyclic if rot else identity
    seen=set()
    cycles=Counter()
    examples={}
    for w in product(range(16),repeat=n):
        if w in seen or w!=norm(w):continue
        y=w
        length=0
        while y not in seen:
            seen.add(y)
            length+=1
            y=norm(forward(y))
        assert y==w
        cycles[length]+=1
        examples.setdefault(length,R.out(w))
    assert len(seen)==sum(k*v for k,v in cycles.items())
    if not rot:
        assert len(seen)==16**n
        a,b=2,1
        for _ in range(n):a,b=b,a+b
        assert cycles[1]==2*4**n+2*(1+a)*2**n
    else:
        from math import gcd
        assert len(seen)==sum(16**gcd(i,n) for i in range(n))//n
    assert cycles[1]>1
    periods=tuple(sorted(k for k in cycles if k>1))
    cost,primes=hit(periods)
    assert all(any(k%p==0 for p in primes) for k in periods)
    # Independent lower bound from cycles of prime power order.
    forced=sorted({l[0] for k in periods if len(l:=list(divisors(k)))==1})
    return dict(n=n,rotations_ignored=rot,states=len(seen),fixed=cycles[1],
           period_counts=dict(sorted(cycles.items())),examples=dict(sorted(examples.items())),
           forced_by_prime_powers=forced,chosen=primes,min_all_changes=1+cost,
           min_all_changes_vacuum_separate=2+cost)

if __name__=='__main__':
    print(json.dumps([classify(n,rot) for n in range(1,6) for rot in (False,True)],indent=2))

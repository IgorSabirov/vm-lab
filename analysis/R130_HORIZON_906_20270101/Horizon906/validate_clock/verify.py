"""Recompute the census, then compare to the parent result and test each listed word."""
import csv, io, json, math, sys, tempfile, subprocess
from collections import defaultdict
from itertools import combinations
from pathlib import Path
if not __debug__:
    raise RuntimeError('Assertions required')
here=Path(__file__).resolve().parent
result=Path(sys.argv[1]) if len(sys.argv)>1 else here.parent/'results'/'clocks.json'
with tempfile.TemporaryDirectory() as tmp:
    exe=Path(tmp)/'orbits'
    subprocess.run(['g++','-std=c++17','-O2','-Wall','-Wextra',str(here/'orbit.cpp'),'-o',str(exe)],check=True)
    records=subprocess.check_output([str(exe)],text=True)
counts=defaultdict(dict)
for row in csv.DictReader(io.StringIO(records)):
    n,cyc,p,k=[int(row[x]) for x in ('n','cyclic','period','orbits')]
    assert p not in counts[n,bool(cyc)]
    counts[n,bool(cyc)][p]=k

# Direct word-level check of the JSON's human-readable witnesses.
def step(w):
    alpha=[(2,1,9,6),(10,5,13,14)]
    h=list(w)
    for i,x in enumerate(w):
        a,b=w[i-1]&3,w[(i+1)%len(w)]&3
        for perm in alpha:
            if x in perm:
                h[i]=perm[(perm.index(x)+(a==3)-(b==3))%4]
    return tuple((left&10)|(right&5) for left,right in zip(h,h[1:]+h[:1]))
def check_example(word,n,cyc,p):
    x=tuple(int(a,16) for a in word)
    assert len(x)==n
    target={x[k:]+x[:k] for k in range(n if cyc else 1)}
    y=x
    for j in range(1,p+1):
        y=step(y)
        assert (y in target)==(j==p),(word,n,cyc,p,j)
# Exhaustive search over all subsets, without the parent's recursive solver.
def solve(periods):
    primes=[]
    for p in range(2,max(periods,default=1)+1):
        if all(p%q for q in primes):
            primes.append(p)
    relevant=[p for p in primes if any(t%p==0 for t in periods)]
    def acceptable(subset):
        product=math.prod(subset)
        return all(math.gcd(t,product)>1 for t in periods)
    cost,chosen=min((sum(s),s) for k in range(len(relevant)+1)
                    for s in combinations(relevant,k) if acceptable(s))
    forced=[]
    for p in relevant:
        power=p
        while power<=max(periods):
            if power in periods:
                forced.append(p)
                break
            power*=p
    return cost,chosen,forced

expected=json.loads(result.read_text())
assert len(expected)==10 and set(counts)=={(r['n'],r['rotations_ignored']) for r in expected}
print('n mode states fixed orbits periods max_period minimum_vacuum_separate prime_set')
for r in sorted(expected,key=lambda row:(row['n'],row['rotations_ignored'])):
    n,cyc=r['n'],r['rotations_ignored']
    hist=counts[n,cyc]
    size=sum(p*k for p,k in hist.items())
    burnside=sum(16**math.gcd(n,j) for j in range(n))//n if cyc else 16**n
    assert size==burnside==r['states'] and hist[1]==r['fixed'] and hist[1]>=2
    assert hist=={int(t):num for t,num in r['period_counts'].items()}
    assert set(hist)=={int(t) for t in r['examples']}
    for p,word in r['examples'].items():check_example(word,n,cyc,int(p))
    cost,chosen,forced=solve(set(hist)-{1})
    assert sorted(chosen)==forced==sorted(r['chosen'])==sorted(r['forced_by_prime_powers'])
    assert cost+2==r['min_all_changes_vacuum_separate'] and cost+1==r['min_all_changes']
    print(n,('cyclic' if cyc else 'indexed'),size,hist[1],sum(hist.values()),len(hist),max(hist),cost+2,','.join(map(str,chosen)) or '-')
print('OK. Histograms, fixed points,',sum(len(d) for d in counts.values()),'example periods, and both clock minima match.')

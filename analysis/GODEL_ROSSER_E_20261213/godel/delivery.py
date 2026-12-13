"""Reversible comparison by number. Finite tests, independent of proof arithmetic."""
import json, sys
from itertools import permutations, product
from math import comb, factorial
from pathlib import Path
from fractions import Fraction
def require(cond):
    if not cond: raise AssertionError
def first(word):
    return next((d for d in word if d),0)
def check(N):
    M=2**(N+1)-1
    B=2**N
    orders=list(permutations(range(N)))
    totals=bad=bad_binary=0
    reachable=set()
    out_binary=set()
    lower_3=set()
    lower_2=set()
    # Generator lists for labelled inputs. Subtracting the same table entry
    # reverses a transaction.
    weights={(i,d): (d*(2**(N-1-i)),d*(2**(N-2-i)) if i<N-1 else int(d==1))
                  for i in range(N) for d in (-1,0,1)}
    for w in product((-1,0,1),repeat=N):
        expected=first(w)
        k=sum(int(d!=0) for d in w)
        entries=[weights[i,d] for i,d in enumerate(w)]
        states=set()
        for perm in orders:
            totals+=1
            r=s=0
            naive=0
            for i in perm:
                a,b=entries[i]
                r=(r+a)%M
                s=(s+b)%B
                naive=naive or w[i]
            states.add((r,s))
            signed=r if r<B else r-M
            require((signed>0)-(signed<0)==expected)
            require((0<s<=B//2)==(expected>0))
            bad+=naive!=expected
            bad_binary+=(naive>0)!=(expected>0)
            for i in reversed(perm):
                a,b=entries[i]
                r=(r-a)%M
                s=(s-b)%B
            require(r==s==0)
        require(len(states)==1)
        r,s=next(iter(states))
        reachable.add(r)
        out_binary.add(s)
        if all(w[:k]):lower_3.add(r)
        if k==N:lower_2.add(s)
    require(len(lower_3)==len(reachable)==M)
    require(len(lower_2)==len(out_binary)==B)
    theory=sum(Fraction(factorial(N)*comb(N,k)*2**(k-1)*(k-1),k) for k in range(1,N+1))
    require(bad==bad_binary==theory)
    require(totals==3**N*factorial(N))
    return dict(N=N,states_3=M,states_2=B,words_times_orders=totals,errors_by_arrival=bad,
                errors_by_number=0,noncanonical_final_states=0,inverse_failures=0)
if __name__=='__main__':
    data=[check(n) for n in range(1,7)]
    f=Path(__file__).parent/'data/delivery.json'
    if sys.argv[1:]==['--record']:
        with f.open('x') as out:out.write(json.dumps(data,indent=2)+'\n')
    else:require(json.loads(f.read_text())==data)
    print(f.name,"OK",data[-1])


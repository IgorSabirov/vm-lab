"""Exact linear motif probabilities per input site, n>=6.
No imports from the previous calculation or from the branch under test."""
from fractions import Fraction as F
from functools import lru_cache
import sys
N=256
# A=0x55, B=0xAA. Low nibble = upper row, high nibble = lower row.
def inverse(x,law):
    c=x&15
    s=(c>>2)|((c&3)<<2)
    if law=='G' and (c&5) and (c&10):s^=c&3
    return (x&240)|s
def constraints(target,sign,law):
    # Each tuple lists all values permitted at ONE post-R site.
    if sign=='+':
        raw=tuple(inverse(t,law) for t in target)
        left,right=170,85
        col=tuple(range(N))
    else:
        raw=target
        left,right=85,170
        col=tuple(inverse(i,law) for i in range(N))
    masks=[(left,raw[0]&left)]
    if len(raw)==2:masks.append((255,(raw[0]&right)|(raw[1]&left)))
    masks.append((right,raw[-1]&right))
    return tuple(tuple((c&mask)==v for c in col) for mask,v in masks)
def calc(pairs):
    # A list of input blocks annotated by source endpoints, output, probability.
    pool=[(x,x,{3:(1,2),12:(8,4)}.get(x,(x,)),F(1,N)) for x in range(N)]
    pool += [(x,y,(x|y,),F(1,N*N)) for x,y in pairs]
    L=[1-F(sum(b==x for a,b in pairs),N) for x in range(N)]
    R=[1-F(sum(a==x for a,b in pairs),N) for x in range(N)]
    def score(bits):
        @lru_cache(None)
        def walk(j,prev):
            if j==len(bits):return R[prev]
            total=F()
            for a,b,y,p in pool:
                if (prev,a) in pairs:continue
                for offset in range(len(y) if j==0 else 1):
                    piece=y[offset:offset+len(bits)-j]
                    if all(bits[j+i][c] for i,c in enumerate(piece)):
                        total+=(L[a] if j==0 else 1)*p*walk(j+len(piece),b)
            return total
        return walk(0,-1)
    for k in (2,3):
        mass=score(((True,)*N,)*k)
        assert mass==1+F(2,N)-F(len(pairs),N*N)
    for sign,law in [('+','S'),('-','S'),('+','G'),('-','G')]:
        ts=[(3,),(12,),(1,2),(8,4)]
        values=[N**6*score(constraints(t,sign,law)) for t in ts]
        assert all(q.denominator==1 for q in values)
        a,b,c,d=map(int,values)
        print(sign+law,a,b,c,d,a+b,c+d,a+b-c-d)
if __name__=='__main__':
    print('Counts per 2^48. Columns: splits(3,C), merges(12,84), split sum, merge sum, net')
    print('Original first rewrite')
    calc({(1,2),(8,4)})
    print('Alternative first rewrite admitting 14 and 82')
    calc({(1,2),(8,4),(1,4),(8,2)})

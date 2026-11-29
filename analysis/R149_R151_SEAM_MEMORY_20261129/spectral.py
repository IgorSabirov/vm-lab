"""Integer checks for the profile theorem, rotation average and unlabelled local probes."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
from math import comb, prod
from fractions import Fraction
import json
import sympy as sp


@cache
def fib(k):
    if k < 0:
        return (-1 if (-k)%2==0 else 1)*fib(-k)
    return k if k<2 else fib(k-1)+fib(k-2)


def profiles(budget, minimum=1):
    yield ()
    for l in range(minimum,budget):
        for rest in profiles(budget-l-1,l):
            yield (l,)+rest


@cache
def polynomial(profile):
    p=(1,)
    for l in profile:
        q=[comb(2*l-j,j) for j in range(l+1)]
        coeff=[0]*(len(p)+l)
        for i,a in enumerate(p):
            for j,b in enumerate(q):
                coeff[i+j]+=a*b
        p=tuple(coeff)
    return p


def hierarchy(bound):
    groups=defaultdict(list); values=set()
    for p in profiles(bound):
        a=polynomial(p); m=sum(p); r=len(p)
        assert sum(a)==prod(fib(2*l+1) for l in p)
        assert sum(a) not in values
        values.add(sum(a))
        assert (a+(0,0))[1:3]==(2*m-r,((2*m-r)**2-6*m+5*r)//2)
        if p: groups[m,r].append(p)
    tested=nonunit=0
    for group in groups.values():
        for p,q in combinations(group,2):
            c,d=Counter(p),Counter(q)
            ell=min(l for l in c.keys()|d.keys() if c[l]!=d[l])
            i=next(i for i,(a,b) in enumerate(zip(polynomial(p),polynomial(q))) if a!=b)
            diff=polynomial(p)[i]-polynomial(q)[i]
            assert (i,diff)==(2*ell+1,c[ell]-d[ell])
            tested+=1; nonunit+=abs(diff)!=1
    return dict(nonconstant_profiles=len(values)-1,pairs=tested,amplitude_not_one=nonunit)


def components(w):
    k=w.index(0)
    return tuple(len(v) for v in ''.join(map(str,w[k:]+w[:k])).split('0') if v)


def det(w):
    if all(w):
        return fib(2*len(w)-1)+fib(2*len(w)+1)-2
    return prod(fib(2*l+1) for l in components(w))


def flip(w,i):
    return w[:i]+(1-w[i],)+w[i+1:]


def probes(w,bit):
    return sorted(det(flip(w,i)) for i,v in enumerate(w) if v==bit)


def matrix(w):
    n=len(w); S=sp.eye(n)[:,list(range(1,n))+[0]]
    P=sp.diag(*w); B=P*(S-sp.eye(n))*P
    return B*B.T


def main():
    tested={n:hierarchy(n) for n in (10,12,14,18,22)}
    assert [(x['pairs'],x['amplitude_not_one']) for x in tested.values()]==[(25,2),(86,13),(249,47),(1749,468),(10031,3272)]
    anchors=[det(tuple(map(int,w))) for w in ('111111','011111','010111','011011')]
    assert anchors==[320,89,26,25]
    assert fib(11)+fib(13)+1==323
    a,b=[tuple(map(int,w)) for w in ('000101','001001')]
    activation=[probes(w,0) for w in (a,b)]
    assert probes(a,1)==probes(b,1)==[2,2] and activation[0]!=activation[1]
    n=6; w1,w2=[tuple(map(int,w)) for w in ('010111','011011')]
    means=[]; I=sp.eye(n)
    for w in (w1,w2):
        mean=sum((matrix(w[k:]+w[:k]) for k in range(n)),sp.zeros(n))/n
        means.append(mean)
    assert means[0]==means[1] and (I+means[0]).det()==sp.Rational(39200,729)
    F=Fraction
    q=tuple(F(3,5)+F(2,5)*F(1,2)**k for k in range(3))
    inverse=[sum((-1)**(k-j)*comb(k,j)/q[j] for j in range(k+1)) for k in range(3)]
    assert q==(1,F(4,5),F(7,10)) and inverse==[1,F(1,4),-F(1,14)]
    return dict(hierarchy=tested,anchors_phi0=anchors,closed_at_2pi_over_3=323,
                activation_determinants=activation,deletion_determinants=[2,2],
                rotation_mean_determinant=str((I+means[0]).det()),
                growth_q=list(map(str,q)),inverse=list(map(str,inverse)),
                counterexample_polynomials=[polynomial(p) for p in ((1,1,4),(2,2,2))])


if __name__=="__main__":
    print(json.dumps(main(),indent=2))

"""Check sensitivity of the sign at L=16 and the kappa=3/2 resonance."""
from collections import Counter,defaultdict
from fractions import Fraction
import numpy as np
from scipy.optimize import brentq
from verify import OUT, manifolds, edges, energy, signature


def lower_pair_coefficients(L):
    _,members=manifolds(L)[0]
    s=[x for x in members if signature(x,L)[:2]==(1,1)]
    W,out=edges(L,s)
    e,Z=np.linalg.eigh(W)
    Z=Z[:,abs(e)<1e-9]
    mats=defaultdict(lambda:np.zeros((Z.shape[1],)*2))
    for y,idx in out.items():
        const=energy(s[0],L,0,1)-energy(y,L,0,1)
        slope=energy(s[0],L,1,1)-energy(y,L,1,1)-const
        c=Z[idx].sum(axis=0)
        mats[const,slope]+=np.outer(c,c)
    return mats


def check():
    mats=lower_pair_coefficients(16)
    def peak(k):
        return np.linalg.eigvalsh(sum(A/(a+b*k) for (a,b),A in mats.items()))[-1]
    for k in [1.02,1.03,1.035,1.038,1.039,1.04,1.041,1.045,1.05,1.06]:
        print(k,peak(k))
    root=brentq(peak,1.02,1.04,xtol=1e-14)
    print('kappa root L16 lower pair',root)
    for L in (8,12):
        for k in (Fraction(26,25),Fraction(6,5),Fraction(3,2)):
            groups=manifolds(L,k.numerator,k.denominator)
            for j,(e,states) in enumerate(groups):
                print('manifold',L,k,j,sorted(Counter(signature(y,L) for y in states).items()))
                # Every cross pair between the original two classes has two opposite denominators.
                main=(1,1,2*j)
                partner=(2,0,2) if j==0 else (0,2,0)
                aa=[y for y in states if signature(y,L)==main]
                bb=[y for y in states if signature(y,L)==partner]
                _,oa=edges(L,aa); _,ob=edges(L,bb)
                paths=defaultdict(list)
                for y in oa.keys()&ob.keys():
                    for i in oa[y]:
                        for t in ob[y]:
                            paths[i,t].append(e-energy(y,L,k.numerator,k.denominator))
                assert paths and all(sorted(g)==[-2*k.numerator,2*k.numerator] for g in paths.values())
    return root


if __name__=='__main__':
    check()

"""Conjugacy controls using three built-in colour rules, step(...,l=...)."""
from itertools import product
import json
import rings as R
if not __debug__: raise RuntimeError("Enable assertions")

def W(g): return R.L(g,1,'S')
def B(z): return W(z[0][::-1]),z[1][::-1]
def D(z): return z[0],R.D(z[1],1)
def I(z): return R.I(*z)
def A(z,l): return R.L(R.Q(z[0]),1,l),R.Q(z[1])
def theta(z,l): return A(B(z),l)
def eq(z,y): return R.canonical(z)==R.canonical(y)

def verify(n):
    stats={l:dict(theta_square_fail=0,reversal_fail=0) for l in ('F','S','G')}
    for cells in product(range(16), repeat=2*n):
        z=cells[:n],cells[n:]
        assert eq(I(D(z)),D(I(z))) and eq(B(I(B(z))),I(z))
        for l,counts in stats.items():
            r=theta(z,l)
            assert len(r[0])==n==len(r[1])
            counts['theta_square_fail']+=int(not eq(theta(r,l),z))
            # Compare theta T and T^-1 theta directly, without assuming theta^2.
            counts['reversal_fail']+=int(not eq(theta(R.step(z,1,l),l), R.step(r,-1,l)))
    for l in ('F','S'):
        assert all(v==0 for v in stats[l].values())
    return dict(n=n,starts=256**n,results=stats)

if __name__=='__main__':
    print(json.dumps([verify(n) for n in (1,2)],indent=2))

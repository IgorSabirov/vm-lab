"""External algebraic certificates for single-component linear histories."""
from fractions import Fraction as F
from itertools import product

from dynamics import linear


def determinants():
    # One parity in time. u0,u1 determine all five samples of a class-1 series.
    p = [(1,0),(0,1)]
    for _ in range(3):
        p.append(tuple(-x-F(3,2)*y for x,y in zip(p[-2],p[-1])))
    out = {}
    for tail in product((-1,1), repeat=4):
        eps = (1,) + tail
        # Put v_j = eps_j * u_j into the class-3 recurrence.
        rows = [tuple(sum(a*b*c for a,b,c in zip((1,2,2,1),eps[i:],col))
                      for col in zip(*p[i:i+4])) for i in (0,1)]
        (a,b),(c,d) = rows
        det = a*d-b*c
        assert det
        out[''.join('+' if x == 1 else '-' for x in eps)] = str(det)
    return out


def series(p, q, signs, n=10):
    y = []
    for _ in range(n):
        y.append(p[0]**2)
        p,q = q,linear(p,q,signs)
    return y


def verify():
    # Nine equal samples followed by distinct tenth ones, in either direction.
    a = series((0,3,0,0), (1,0,0,0), (1,1,1,-1))
    b = series((0,2,0,0), (1,0,-1,0), (1,1,1,1))
    assert a[:9] == b[:9] == [0,1,0,4,0,4,0,1,0]
    assert (a[9],b[9]) == (F(1,4),0)
    # Exceptional weight w^2=2/3. Store odd layers in units of w.
    # Both classes get exactly the same two initial vectors.
    curves = []
    for sign in (-1,1):
        edges = (1,1,1,sign)
        q = {0:(1,0,1,0), 1:(0,F(3,2),0,F(1,2))}
        for d in (-1,1):
            t = 0 if d<0 else 1
            for _ in range(64):
                factor = F(2,3) if t%2 else F(1)
                q[t+d] = tuple(factor*(edges[i-1]*q[t][i-1]+edges[i]*q[t][(i+1)%4])
                               - q[t-d][i] for i in range(4))
                t += d
        assert all(q[t][0]==0 for t in q if t%2)
        assert all(q[t][0]==q[t][2] for t in q if t%2==0 and sign==1)
        curves.append({t:q[t][0] for t in q})
    x,y = curves
    assert all(y[t]==(-1 if (t//2)%2 else 1)*x[t] for t in x)
    return dict(determinants=determinants(), nine_then_split=[a,b],
                exceptional_weight_squared="2/3")

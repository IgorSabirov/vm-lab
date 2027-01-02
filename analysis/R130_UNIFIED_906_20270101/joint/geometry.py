"""External structural observables. The state evolution never calls these."""
from .wave import _weights
from .. import kernel, lower as rings


def admission(upper, lower, mask=511, limit=50000):
    """First possible rewrite, independent of colour, on a moving two-row ring.

    Iterate the unmodified fixed-size projection in the frame of the A carriers.
    Only a full cycle can certify a lock. A timeout is reported as unknown.
    """
    if not upper or len(lower)>len(upper) or limit < 1:
        raise ValueError('invalid rows or cycle bound')
    n=len(upper)
    A={i for i,c in enumerate(upper) if int(c,16)&5}
    B={i for i,c in enumerate(upper) if int(c,16)&10}
    w=bytes(rings.read(kernel.prepare(lower.ljust(n,'0'),mask)))
    origin=w,B
    first=last=None
    for t in range(limit):
        v=kernel.collide(w,1) if mask&16 else w
        if mask&256 and any(not v[i] and (i in B or any(
                j in B and j not in A and not v[j] for j in ((i-1)%n,(i+1)%n))) for i in A):
            if first is None:
                first=t+1
            last=t
        w=bytes((a&5)|(v[j-1]&10) for j,a in enumerate(v))
        B={(i+1)%n for i in B}
        if (w,B)==origin:
            return dict(period=t+1, locked=first is None, first_plus=first,
                        first_minus=None if last is None else t+1-last)
    return dict(period=None, locked=None, first_plus=first, first_minus=None)


def events(wave, sign):
    """Expected counts by type. Read the input of + or the output of −.

    At either boundary the old lower row must first be mapped by D. The two
    rewrites are inverses, so the roles of the types are exchanged on −.
    """
    if sign not in (-1,1):
        raise ValueError('expected ±1')
    out=dict(split_3=0.,split_C=0.,merge_12=0.,merge_84=0.)
    if not wave.mask&256:
        return out
    s1,s2,m1,m2 = list(out) if sign==1 else ('merge_12','merge_84','split_3','split_C')
    for (_,b,w,_),p in _weights(wave.z):
        v=kernel.collide(w,1) if wave.mask&16 else w
        z=[-1 if k else x&15 for x,k in zip(b,v)]
        for i,x in enumerate(z):
            pair=(z[i-1],x)
            if x==3:out[s1]+=p
            elif x==12:out[s2]+=p
            elif pair==(1,2):out[m1]+=p
            elif pair==(8,4):out[m2]+=p
    return out

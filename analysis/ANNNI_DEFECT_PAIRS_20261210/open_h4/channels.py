"""Decompose the largest canonical cross element by virtual midpoint and return terms."""
from collections import defaultdict
import numpy as np
from orders import levels,evaluate,signature,q


def example(L,E,P,outputs):
    cs,j3,j4,Q,R,B,F,Z,k=outputs
    a,d2,k3,k4=cs
    n=sum(signature(y,L)[:2]==(1,1) for y in P)
    raw=k4[:n,n:].toarray()
    i,j=np.unravel_index(np.argmax(np.abs(raw)),raw.shape)
    j+=n
    c=R@B; g2=c.T@c
    mid=F@c
    rows_i=mid[:,i].toarray().ravel()
    rows_j=mid[:,j].toarray().ravel()
    w=rows_i*rows_j*R.diagonal()
    contributions=defaultdict(float)
    for r in np.where(abs(w)>1e-12)[0]:
        contributions[signature(Q[r],L)]+=w[r]
    def anti(x,y):
        return x@y+y@x
    h3=c.T@F@R@c
    g30=c.T@R@c
    terms=[j4[i,j],-anti(h3+h3.T,a)[i,j]/2,anti(g30,a@a)[i,j]/2,-anti(g2,d2)[i,j]/2]
    print('maximum element',L,E/q,i,j,'states',P[i],P[j],f'differ at {[b for b in range(L) if ((P[i]^P[j])>>b)&1]}','total',raw[i,j-n], 'terms',terms,'midpoints',dict(contributions))
    return dict(first=P[i],second=P[j],terms=list(map(float,terms)),
                raw_midpoint={str(g):v for g,v in contributions.items()})

if __name__=='__main__':
    for L in (8,12):
        for E,P in levels(L):
            example(L,E,P,evaluate(L,E,P))

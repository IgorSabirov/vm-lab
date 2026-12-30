"""Rule out visits to any member 2330^r after t=0 on each forward orbit."""
import family as O, parity as E
from family import I,Linear
def is_start(state):
    n,y,c=state
    if c!=(1,1,1,1,1):return False
    for b in y[2:]:
        rel=[I.mod(t-b,n) for t in y]
        if 1 in rel[2:] and 2 in rel[2:] and 1 in rel[:2] and 2 in rel[:2]:return True
    return False
def novisit(odd,m,enter):
    j=Linear(0,0,1)
    if enter:
        X=O.formal((3+odd+2*m,(1,2,0,1,2),(1,1,1,1,1)))
        duration=163+18*m if odd else 1637+250*m
    else:
        X=O.formal((O.target if odd else E.anchor)(1,m,j))
        duration=270+14*m+126*j if odd else 718+62*m+124*j
    dt=Linear(0)
    while dt<duration:
        if not (enter and dt==0) and is_start(X):
            raise ValueError((m,odd,enter,X,dt))
        u,X,_=I.tick(X,2,1)
        dt+=u
    assert dt==duration
    print(odd,m,enter,'no later visit')
if __name__=='__main__':
    for odd in (1,0):
        for enter in (True,False):
            E.cover(novisit,odd,Linear(0,1,0),enter)

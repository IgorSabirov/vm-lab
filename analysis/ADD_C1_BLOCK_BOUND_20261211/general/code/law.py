"""Exact C1 collision calendar. Input is one pre-interaction word after mergers."""
from collections import defaultdict


def readings(word):
    """Return (T0, T1-T0, pq) per (initial b position, initial a position).
    O(L + p*(p+q)) time, output size pq. There is no forward stepping.
    """
    w=tuple(map(int,word))
    L=len(w)
    if not L or any(x not in range(4) for x in w):
        raise ValueError("Use a nonempty ring with digits 0..3")
    if any(x==1 and w[(i+1)%L]==2 for i,x in enumerate(w)):
        raise ValueError("Initial mergers: first evolve to the merger-free regime")
    occupied=[(i,x) for i,x in enumerate(w) if x]
    pq=sum(x&1 for x in w)*sum(x>>1 for x in w)
    result={}
    if not pq:
        return result
    for j,(b,symbol) in enumerate(occupied):
        if not symbol&2:
            continue
        nb=cost=0
        for lap in (0,1):
            for i,x in occupied[j:]+occupied[:j]:
                r=(i-b)%L+lap*L
                if x&1:
                    when=r+cost
                    if not lap:
                        result[b,i]=when
                    else:
                        first=result[b,i]
                        result[b,i]=(first,when-first,pq)
                # Site r is internal only for endpoints strictly beyond it.
                if r:
                    nb+=x>>1
                    if x&1:
                        cost+=nb
    return result


def time_of(record,k):
    t,v,u=record
    return t+k*v+k*(k-1)//2*u


def calendar(records,horizon):
    """All events on [0,horizon), with persistent particle identities."""
    events=defaultdict(list)
    for key,clock in records.items():
        t,gap,increment=clock
        while t<horizon:
            events[t].append(key)
            t+=gap
            gap+=increment
    return events


def block(word):
    records=readings(word)
    L=len(word)
    gain=sum(first<L for first,_,_ in records.values())
    return dict(L=L, gain=gain, maximum=len(records),
                saturated=(gain==len(records)), deficit=len(records)-gain,
                slack=min((L-t for t,_,_ in records.values()),default=None))


def minimum(p,q):
    if p<1 or q<1:
        raise ValueError("positive populations required")
    if min(p,q)==1:
        return p*q
    if p==q==3:
        return 6
    return p*q-2


def witness(p,q,extra=0):
    """A preparation at minimum + extra, p=a, q=b."""
    if extra<0 or p<1 or q<1:
        raise ValueError
    if min(p,q)==1:
        w='2'*(q-1)+'3'+'1'*(p-1)
    elif p==q==3:
        w='30'*3
    else:
        w='2'*(q-2)+'33'+'1'*(p-2)+'0'*(p*q-p-q)
    return w+'0'*extra

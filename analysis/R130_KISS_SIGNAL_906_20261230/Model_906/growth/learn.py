"""The learner and decoder have no dependency on any dynamics module."""
from itertools import groupby

def marker(q):
    _,x,c=q
    return c,tuple(tuple(i for i,v in enumerate(x) if v==p) for p in sorted(set(x)))

def diff(a,b):
    n,x,c=a
    m,y,d=b
    return m-n,tuple((j-i+m//2)%m-m//2 for i,j in zip(x,y)),tuple(i^j for i,j in zip(c,d))

def program(q):
    return [(cmd,len(list(repetitions))) for cmd,repetitions in
            groupby(diff(e,f) for e,f in zip(q,q[1:]))]

def discover(stream):
    first=next(stream)
    key=marker(first)
    times=[0]
    segment=[first]
    prev=None
    for t,point in enumerate(stream,1):
        segment.append(point)
        if marker(point)!=key: continue
        times.append(t)
        code=program(segment)
        if prev is not None and [a for a,_ in prev[1]]==[a for a,_ in code]:
            start,old=prev
            n0=start[0]
            stride=segment[0][0]-n0
            assert stride!=0
            return dict(times=times,seed=start,stride=stride,
                        commands=[(cmd,i,j-i) for (cmd,i),(_,j) in zip(old,code)]),point
        prev=segment[0],code
        segment=[point]
    raise ValueError('No two successive matching command words found')

def plan(model,n):
    dn=n-model['seed'][0]
    for cmd,k,j in model['commands']:
        shift,rem=divmod(j*dn,model['stride'])
        if rem or k+shift<0:raise ValueError('duration undefined')
        yield cmd,k+shift

def forecast(model,seed):
    n,x,c=seed
    for (dN,dx,dc),reps in plan(model,n):
        for _ in range(reps):
            n+=dN
            x=tuple((e+f)%n for e,f in zip(x,dx))
            c=tuple(e^f for e,f in zip(c,dc))
            yield n,x,c

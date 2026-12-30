"""All carrier starts from E times, IDs, known positional support and one bit per E."""
import collections, itertools
from local import angles, dense, mask, row

sigma, tau = (0, 2, 1, 3), (0, 2, 3, 1)
decode = {(0,1):1, (1,1):2, (1,0):3}

def F(c,r,sign):
    assert r>0
    return (tau[c if r%2 else sigma[c]] if sign>0 else
            (tau.index(c) if r%2 else sigma[tau.index(c)]))

def record(w,sign):
    """Sensor scheduling requires only the carrier counts and E tags."""
    occ = tuple(tuple(map(bool,c)) for c in angles(w))
    counts = tuple(map(sum,zip(*occ)))
    assert min(counts)>0
    z=dense.parse(w)
    side=0
    samples=collections.Counter()
    result=[]
    for t in itertools.count():
        y,z=dense.step(z,sign)
        step=[]
        for a,b,x,y,d in row(y,sign):
            samples[(a,b)[side]]+=1
            step.append((a,b,(x,y)[side]>>1))
        result.append(tuple(step))
        if all(samples[j]>=2 for j in range(counts[side])):
            if side==1:
                return occ,result
            side=1
            samples.clear()

def restore(occ,log,sign):
    """The decoder gets no mask, colour pair, sign of edit or initial palette."""
    pos=[[i for i,p in enumerate(occ) if p[u]] for u in (0,1)]
    times=collections.defaultdict(list)
    reads=collections.defaultdict(list)
    side=0
    for t,step in enumerate(log):
        for a,b,v in step:
            times[0,a].append(t)
            times[1,b].append(t)
            key=(side,(a,b)[side])
            reads[key].append((len(times[key])-1,v))
        if side==0 and all(len(reads[0,j])>=2 for j in range(len(pos[0]))):
            side=1
    initial=[[0,0] for p in occ]
    for u in (0,1):
        for j,i in enumerate(pos[u]):
            ev=times[u,j]
            (k,x),(l,y)=reads[u,j][:2]
            assert l==k+1
            if sign>0:
                c=decode[x,y]
            else:
                c=F(decode[y,x],ev[l]-ev[k],1)
            for t in range(k,0,-1):
                c=F(c,ev[t]-ev[t-1],-sign)
            if sign>0:
                c=F(c,ev[0],-1) if ev[0] else c
            else:
                c=(tau if all(occ[i]) else sigma)[sigma[c] if ev[0]%2 else c]
            initial[i][u]=c
    return ''.join(mask(*pair) for pair in initial)

def one_pair(x,y,r,sign,orient):
    """x,y are upper-bit sums. orient is A's bit at the first odd sum."""
    if sign<0:
        x,y=y,x
    if x%2==y%2==0:
        c=decode[x//2,y//2]
        first=(c,c)
    else:
        missing=decode[2-x,2-y]
        first=tuple(sorted({1,2,3}-{missing}))
    last=tuple(F(c,r,1) for c in first)
    if sign<0:
        first,last=last,first
    if first[0]!=first[1]:
        odd=first if sum(c>>1 for c in first)==1 else last
        if odd[0]>>1!=orient:
            first,last=first[::-1],last[::-1]
    return first,last

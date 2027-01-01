from itertools import product
from pathlib import Path
import json
import sys
sys.path.insert(0,str(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent.parent/'inputs/Horizon/Horizon906/src'))
import rings as R

def charge(w):
    return (*R.charge(w),sum((x&x>>2&3).bit_count() for x in w),
           sum(bool(x&5)+(x&3==3)*((y>>1)&1) for x,y in zip(w,w[1:]+w[:1]))%2)

def trial(z,s,skip=False):
    g,w=z
    if s<0:g,w=R.Q(R.L(g,-1,'G'),-1),R.Q(w,-1)
    if s>0:
        d=R.D(w,1)
        hits=sum(x!=y for x,y in zip(w,d))
        w=d
    p=tuple(x if not y else -1 for x,y in zip(g,w))
    events=[(i,x) for i,x in enumerate(p) if x in R.splits or (x,p[(i+1)%len(p)]) in R.joins]
    if not skip:g,w=R.I(g,w)
    if s>0:g,w=R.L(R.Q(g),1,'G'),R.Q(w)
    if s<0:
        d=R.D(w,-1)
        hits=sum(x!=y for x,y in zip(w,d))
        w=d
    return (g,w),events,hits

def start(X,Y,z):
    return [((15,)*9,a+b+z) for a,b in product([X,Y],repeat=2)]

def OUT(x):
    return list(map(R.out,x))

def test(X,Y,z,s,T=16,clean=True):
    states=start(X,Y,z)
    trace=[]
    for t in range(1,T+1):
        after,ev,hit=zip(*(trial(w,s) for w in states))
        assert all(R.step(a,s)==b for a,b in zip(states,after))
        trace.append(dict(step=s*t,states=list(map(OUT,after)),events=ev,hits=hit))
        if not any(ev):
            states=after
            continue
        if not any(ev[:3]) and len(ev[3])==1 and ev[3][0][1] in (3,12):
            u,v=after[3],trial(states[3],s,True)[0]
            control=[]
            extra=[]
            continuation=after
            for k in range(1,3 if clean else T+1):
                a,b=u,v
                u,eu,h=trial(u,s)
                v,evv,j=trial(v,s)
                assert R.step(a,s)==u and R.step(b,s)==v
                if clean and (eu or evv):return
                continuation,ee,hh=zip(*(trial(w,s) for w in continuation))
                extra.append(dict(step=s*(t+k),states=list(map(OUT,continuation)),events=ee,hits=hh))
                control.append(dict(step=s*(t+k),normal=OUT(u),skip=OUT(v),hits=[h,j],events=[eu,evv]))
                if h!=j:return dict(event=s*t,trace=trace,control=control,following=extra,
                                    skip_at_event=OUT(trial(states[3],s,True)[0]))
        if not clean:
            states=after
            continue
        return

def pairs():
    groups={}
    for x in product((1,2,3,4,6,8,9,12),repeat=3):
        key=tuple(y&3 for y in x),charge(x)
        groups.setdefault(key,[]).append(x)
    return [(x,y) for g in groups.values()for x,y in product(g,repeat=2)if x!=y]

def bits(w):
    return [sum((x>>k)&1 for x in w)for k in range(4)]

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    z=R.read('333')
    pp=pairs()
    strict=[(x,y) for x,y in pp if bits(x)==bits(y)]
    keep=[]
    for x,y in strict:
        st=start(x,y,z)
        assert len({charge(w)for g,w in st})==1
        assert len({tuple(j&3 for j in w)for g,w in st})==1
        a=test(x,y,z,1)
        if a:
            b=test(x,y,z,-1)
            if b:
                keep.append(dict(blocks=[R.out(x),R.out(y),R.out(z)],
                        starts=list(map(OUT,st)),
                        M_C_R_H_Pi=charge(st[0][1]),a_b_r_s=bits(st[0][1]),
                        plus=a,minus=b))
    X,Y,Z=map(R.read,['368','32C','368'])
    st=start(X,Y,Z)
    assert (X,Y) in strict
    assert len({charge(w)for g,w in st})==1
    related=dict(blocks=['368','32C','368'],starts=list(map(OUT,st)),
                 M_C_R_H_Pi=charge(st[0][1]),a_b_r_s=bits(st[0][1]),
                 plus=test(X,Y,Z,1,clean=False),minus=test(X,Y,Z,-1,clean=False))
    print(json.dumps(dict(ordered_pairs=len(pp),matched_bits=len(strict),found=len(keep),
                          order=['00','01','10','11'],cases=keep,related=related),indent=2))

"""All return times of complete four-state centre fibres, both laws, both signs.
The finite orbit calculation also checks the 1024-step census in block.csv.
"""
from pathlib import Path
import csv, json
from math import gcd, lcm
from itertools import permutations, product
from collections import Counter, defaultdict

HERE=Path(__file__).resolve().parent
assert __debug__
D=(0,1<<4,1<<13,(1<<4)+(1<<13))
ALL=list(permutations(range(1,4)))
centres=[z for z in range(1<<18) if not z & D[-1]]


def grid(z):
    return ''.join(str(((z>>i)&1)+2*((z>>(i+9))&1)) if i!=4 else '*' for i in range(9))


def table(m,wrap):
    def rule(x):
        y=0
        for i in range(9):
            axial=diag=0
            for a,b in product(range(-1,2),repeat=2):
                if not (a or b):continue
                u,v=i%3+a,i//3+b
                if not wrap and (min(u,v)<0 or max(u,v)>2):continue
                bit=(x>>(u%3+3*(v%3)))&1
                if a*b:diag+=bit
                else:axial+=bit
            if not diag and 1<=axial<=m:y|=1<<i
        return y
    f=list(map(rule,range(512)))
    F=[(z>>9) | ((f[z>>9]^(z&511))<<9) for z in range(1<<18)]
    assert all(((F[z]&511)<<9|((F[z]>>9)^f[F[z]&511]))==z for z in range(len(F)))
    return F


def crt(a,b,c,d):
    # Intersect two arithmetic progressions over the integers.
    g=gcd(b,d)
    if (c-a)%g:return None
    k=((c-a)//g*pow(b//g,-1,d//g))%(d//g)
    return a+b*k,b*(d//g)


def solve(m,wrap,check):
    F=table(m,wrap)
    pos=[0]*len(F)
    oid=[-1]*len(F)
    lengths=[]
    for z in range(len(F)):
        if oid[z]>=0:continue
        y=z
        t=0
        while oid[y]==-1:
            oid[y]=len(lengths)
            pos[y]=t
            t+=1
            y=F[y]
        assert y==z
        lengths.append(t)
    parts=defaultdict(list)
    for z in centres:
        parts[oid[z],tuple(sorted(oid[z+i] for i in D[1:]))].append(z)
    sig=defaultdict(Counter)
    c=Counter()
    best={}
    special=[]
    for pool in parts.values():
        for z in pool:
            events=[]
            L=lcm(*(lengths[oid[z+i]] for i in D))
            for y in pool:
                for p in ALL:
                    ans=0,1
                    for i,j in zip(D,(0,)+tuple(D[x] for x in p)):
                        if oid[z+i]!=oid[y+j]:
                            ans=None
                            break
                        ans=crt(*ans,pos[y+j]-pos[z+i],lengths[oid[z+i]])
                        if ans is None:break
                    if ans is None:continue
                    tau,r=ans
                    assert r==L
                    label='0'+''.join(map(str,p))
                    t=tau or L
                    events.append((t,label,y))
                    for d,s in ((1,t),(-1,L-tau)):
                        n=0 if s>1024 else (1024-s)//L+1
                        sig[d,label]['background_hits']+=1
                        sig[d,label]['hits_through_1024']+=n
                        if z==y:
                            sig[d,label]['returns_to_same_background']+=1
                            if wrap or s%2==0 or L%2==1:
                                sig[d,label]['returns_including_exterior']+=1
                            sig[d,label]['same_through_1024']+=n
                        if (d,label) not in best or s<best[d,label][0]:
                            best[d,label]=(s,grid(z),grid(y),L)
            events.sort()
            assert events[-1]==(L,'0123',z)
            c[len(events)]+=1
            if len(events)>=3:
                special.append(dict(start=grid(z),period=L,events=[(t,a,grid(b)) for t,a,b in events]))
    for d in [-1,1]:
        for pp in ALL:
            k='0'+''.join(map(str,pp))
            s=sig[d,k]
            assert s['hits_through_1024']==check[wrap,m,d,k][0]
            assert s['same_through_1024']==check[wrap,m,d,k][1]
    return dict(mode=m,periodic=wrap,cycles=len(lengths),longest=max(lengths),times_per_period=dict(c),
                counts=[dict(direction=d,word=k,first=best.get((d,k)),**s) for (d,k),s in sorted(sig.items())],
                multiple_clean_times=special)


if __name__=='__main__':
    with (HERE/'block.csv').open() as f:
        check={(int(x['periodic']),int(x['m']),int(x['dir']),x['map']):(int(x['clean0123']),int(x['reset'])) for x in csv.DictReader(f)}
    ans=[solve(m,w,check) for m,w in product((1,2),(0,1))]
    for r in ans:print(r['mode'],r['periodic'],r['times_per_period'],len(r['multiple_clean_times']))
    (HERE/'all_times.json').write_text(json.dumps(ans,indent=2,sort_keys=True)+'\n')

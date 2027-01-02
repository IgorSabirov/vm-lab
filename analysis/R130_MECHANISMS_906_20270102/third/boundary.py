"""Finite-volume check by following the inverse tokenization on a periodic lift.
Input cells use the same byte packing as third.py. Endpoint conditions are
256-bit masks of admissible raw cells. A fixed endpoint uses one bit.
"""
import argparse
import csv
import itertools as it
from third import PAIR,SPLIT,LEFT,RIGHT,terms,N,DEN
ALL=(1<<256)-1
MASK={(a,k):sum(1<<j for j in range(256) if bool(j&a)==k)
      for a in (16,32) for k in (0,1)}
BIT=[1<<j for j in range(256)]
SCALE=[256**j for j in range(N+1)]

def invert_word(x):
    out=[]
    i=0
    while i<len(x):
        if i+1<len(x) and (x[i],x[i+1]) in PAIR:
            out.append(PAIR[x[i],x[i+1]])
            i+=2
        else:
            out.extend(SPLIT.get(x[i],(x[i],)))
            i+=1
    return bytes(out)

def variants(x,lb,rb):
    # Split across either end, or forbid the incoming raw merge.
    raw=invert_word(x)
    left=[(raw[0],lb)]
    right=[(raw[-1],rb)]
    if x[0] in LEFT:
        assert lb==ALL and raw[0]==x[0]
        u=LEFT[x[0]]
        left=[(raw[0],ALL^BIT[u]),(PAIR[u,x[0]],ALL)]
    if x[-1] in RIGHT:
        assert rb==ALL and raw[-1]==x[-1]
        u=RIGHT[x[-1]]
        right=[(raw[-1],ALL^BIT[u]),(PAIR[x[-1],u],ALL)]
    if len(raw)==1:
        assert len(left)==len(right)==1
        yield raw,lb,rb
    else:
        for (u,l),(v,r) in it.product(left,right):
            yield bytes([u])+raw[1:-1]+bytes([v]),l,r

def accumulate(acc,w,raw,l,r):
    # acc[-1] holds the infinite value. Each smaller n holds a correction.
    k=len(raw)
    d=k+int(l!=ALL)+int(r!=ALL)
    assert d<=N
    inf,remainder=divmod(l.bit_count()*r.bit_count()*SCALE[N-k], 65536)
    assert remainder==0
    acc[-1]+=w*inf
    for n in range(2,d):
        if n>k:
            assert n==k+1 and l!=ALL and r!=ALL
            valid=(l&r).bit_count()
        elif raw[n:]!=raw[:-n]:
            valid=0
        else:
            valid=int(bool((BIT[raw[n-1]]&l) and (BIT[raw[k%n]]&r)))
        acc[n]+=w*(valid*SCALE[N-n]-inf)
    return d

# A separate definition of each gate and colour in terms of integer bits.
def col(x,s,law):
    c=x&15
    swap=((c&3)<<2)|(c>>2)
    if law=='G' and (c&5) and (c&10):
        swap^=c&(12 if s==1 else 3)
    return (x&240)|swap

def dpreimage(y,s,left_gate,right_gate):
    D=dict(zip((2,1,9,6,10,5,13,14),(1,9,6,2,5,13,14,10)))
    I={v:k for k,v in D.items()}
    w=[b>>4 for b in y]
    g=[left_gate]+[int(u%4==3) for u in w]+[right_gate]
    for j in range(len(w)):
        diff=s*(g[j+2]-g[j])
        if diff:
            w[j]=(D if diff==1 else I).get(w[j],w[j])
    return [(v<<4)|(a&15) for a,v in zip(y,w)]

def exact(law,s,rows=None):
    stationary=170 if s==1 else 85
    motion=255^stationary
    free_l=[u for u in range(256) if not (u&stationary)]
    free_r=[u for u in range(256) if not (u&motion)]
    acc=[0]*(N+1)
    maxd=0
    parts=[]
    for branch,terms0 in terms(law,s).items():
        sign=1 if len(branch)==1 else -1
        subtotal=[0]*(N+1)
        for y,c in terms0.items():
            # If D cannot possibly alter a boundary, exterior gates need not be inspected.
            active=(2,1,9,6,10,5,13,14)
            lg=range(2) if y[0]>>4 in active else (None,)
            rg=range(2) if y[-1]>>4 in active else (None,)
            for gl,gr in it.product(lg,rg):
                u=dpreimage(y,s,gl or 0,gr or 0)
                v=[col(x,-1,law) for x in u] if s==1 else u
                center=[(a&motion)|(b&stationary) for a,b in zip(v,v[1:])]
                if s<0:center=[col(x,1,law) for x in center]
                for l in free_l:
                    if gl and not l&48: continue
                    lb=MASK[stationary&48,gl] if gl is not None and l&48 else ALL
                    a=(v[0]&stationary)|l
                    if s<0:a=col(a,1,law)
                    for r in free_r:
                        if gr and not r&48: continue
                        rb=MASK[motion&48,gr] if gr is not None and r&48 else ALL
                        b=(v[-1]&motion)|r
                        if s<0:b=col(b,1,law)
                        x=[a]+center+[b]
                        for raw,ll,rr in variants(x,lb,rb):
                            maxd=max(maxd,accumulate(subtotal,c*sign,raw,ll,rr))
        parts.append(subtotal)
        acc=[x+y for x,y in zip(acc,subtotal)]
    assert len(parts)==4 and acc[-1]%(DEN>>72)==0
    if rows is not None:
        # All event columns carry their sign. No small-ring correction at n=N.
        for n in range(2,N+1):
            entries=[u[-1]+(u[n] if n<N else 0) for u in parts]
            assert all(x%SCALE[N-n]==0 for x in entries)
            assert entries[0]>=0 and entries[1]>=0 and entries[2]<=0 and entries[3]<=0
            rows.append([law,s,n,SCALE[n],*(x//SCALE[N-n] for x in entries),sum(entries)//SCALE[N-n]])
    print(law,s,'max coverage',maxd,'infinite numerator / 2^72',acc[-1]//(DEN>>72),flush=True)
    for n in range(2,N):
        val=acc[-1]+acc[n]
        assert val%SCALE[N-n]==0 and acc[n]%(DEN>>72)==0
        print(law,s,n,'sum d3',n*(val//SCALE[N-n]),'per-site correction on 2^72 scale',acc[n]//(DEN>>72),flush=True)
    return [acc[-1]+acc[n] for n in range(2,N)]+[acc[-1]]

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--events',help='write exact per-site signed event counts to a new CSV')
    args=parser.parse_args()
    rows=[]
    for law in ('G','S'):
        p,m=exact(law,1,rows),exact(law,-1,rows)
        for n,(a,b) in enumerate(zip(p,m),start=2):
            assert (b-a)%(DEN>>72)==0
            print('gap',law,n,(b-a)//(DEN>>72),flush=True)
    if args.events:
        with open(args.events,'x',encoding='utf-8',newline='') as f:
            w=csv.writer(f,lineterminator='\n')
            w.writerow(['law','sign','n','denominator','split_3','split_C','minus_merge_12','minus_merge_84','d3'])
            w.writerows(rows)

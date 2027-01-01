"""Finite audits, same-law erasure maps, line example and observation quotients."""
from itertools import product
from pathlib import Path
from collections import defaultdict, Counter
import json
import rings as R
import Hybrid_906 as U
if not __debug__:
    raise RuntimeError("Enable assertions")

def F(w):return R.Q(R.D(w,1))
def B(w):return R.D(R.Q(w,-1),-1)
def J(w):return R.Q((w[0],)+w[:0:-1])
def P(w):return tuple(x & ~((x&3)<<2) for x in w)
def H(w):return sum(((x&3)&(x>>2)).bit_count() for x in w)
def supp(w):return tuple(int(x!=0) for x in w)
def charges(w):
    m,c,r=R.charge(w)
    return m,c-r,H(w)
def maps():
    def enc(k): return (k&1)+2*(k&2)
    maps=[]
    nclear=0
    for a,b in product(product(range(4),repeat=3),repeat=2):
        f=(0,)+a
        g=(0,)+b
        t=tuple(enc(f[(x&1)+((x&4)>>1)])+2*enc(g[((x&2)>>1)+((x&8)>>2)]) for x in range(16))
        clear=all((v & x)==v for x,v in enumerate(t))
        nclear+=clear
        def hit(x,y,op):
            return op.get(x,x) if y&3==3 else x
        if all(t[hit(x,y,d)]==hit(t[x],t[y],d) for d in [R.dr,R.dl] for x,y in product(range(16),repeat=2)):
            maps.append(dict(A=f,B=g,word=R.out(t),rank=len(set(t)),only_deletes=clear,
                      fixed=R.out(i for i,v in enumerate(t) if i==v),idem=all(t[t[i]]==t[i] for i in range(16))))
    assert len(maps)==5 and nclear==256
    assert {d['word'] for d in maps if d['only_deletes']}=={'0'*16,R.out(P(range(16))),R.out(range(16))}
    return dict(preserve_zero_and_Q=4096,clear_only_and_Q=nclear,commute_with_D_too=maps)

def audit():
    rows=[]
    for n in range(1,5):
        hvar=0
        masks=Counter()
        for w in product(range(16),repeat=n):
            d=R.D(w,1)
            y=R.Q(d)
            assert B(y)==w and J(J(w))==w and J(F(J(w)))==B(w)
            assert any(w)==any(y) and charges(w)==charges(y)
            assert R.D(P(w),1)==P(d) and R.Q(P(w))==P(R.Q(w))
            assert H(w)==H(d)==H(R.Q(w)) and supp(P(w))==supp(w)
            assert P(w)==P(P(w)) and R.charge(w)[2]-R.charge(P(w))[2]==H(w)
            assert all((v&x)==v for v,x in zip(P(w),w))
            masks[P(w)]+=1
            hvar+=int(P(w)!=w)
            a,b=tuple(x&5 for x in w),tuple(x>>1&1 for x in w)
            fixed=len(set(a))==1 and (not (a[0]&1) or not any(b) or all(v or b[i-1] for i,v in enumerate(b)))
            assert fixed==(y==w)
        assert len(masks)==9**n and all(v==2**R.charge(k)[0] for k,v in masks.items())
        e=U.named((0,)*n)
        e1=U.forward(e,U.EPS)
        e2=U.forward(e1,U.EPS)
        assert not U.equal(e,e1) and U.equal(e,e2)
        assert all(not any(U.word(u)) for u in (e,e1,e2))
        rows.append(dict(n=n,words=16**n,changed_by_P=hvar,reduced=len(masks),empty_named_period=2))
    joint=0
    for n in (1,2):
        for g,w in product(product(range(16),repeat=n),repeat=2):
            for sign in (-1,1):
                g1,w1=R.step((g,w),sign)
                assert R.step((g,P(w)),sign)==(g1,P(w1))
                assert H(w1)==H(w)
                joint+=1
    return dict(rings=rows,joint=joint)

def line(T=128):
    # No wrap-around: the occupied support can move by at most one cell per step.
    L=2*T+9
    def flat(d):return tuple(d.get(i,0) for i in range(-L,L+1))
    def sparse(w):return {i-L:x for i,x in enumerate(w) if x}
    def j(w):return R.Q(w[::-1])
    def predicted(t):
        if not t:return {0:3,1:6}
        if t>=1:return {-t:1,0:2,1:2}
        k=(-t-1)//2
        if t%2:return {k:1,k+1:3,2*k+2:4}
        return {k+1:3,k+2:2,2*k+3:4}
    start=flat(predicted(0))
    assert sparse(j(start))=={-2:4,-1:3,0:2}
    assert R.charge(start)==R.charge(j(start))==(3,1,1)
    tracks={}
    for sign,step in [(1,F),(-1,B)]:
        w=start
        v=j(start)
        single=flat({0:1})
        for i in range(T+1):
            t=i*sign
            assert sparse(w)==predicted(t) and charges(w)==(3,0,0)
            assert v==j(flat(predicted(-t))) and charges(v)==(3,0,0)
            assert sparse(single)=={-t:1}
            if i<=12 or i==T:
                tracks[t]={'36':sparse(w),'J36':sparse(v),'single':sparse(single)}
            w,v,single=map(step,(w,v,single))
    return dict(half_width=L,T=T,checked_times=2*T+1,series={t:tracks[t] for t in sorted(tracks)})

def normalize(y):
    d={}
    return [d.setdefault(x,len(d)) for x in y],len(d)

def refine(tags,p):
    c,k=normalize(tags)
    counts=[k]
    prev=None
    while True:
        z,m=normalize((x,c[p[j]]) for j,x in enumerate(c))
        if k==m:
            assert z==c
            break
        counts.append(m)
        prev,c,k=c,z,m
    pair=None
    if prev:
        first={}
        for i,t in enumerate(prev):
            j=first.setdefault(t,i)
            if c[i]!=c[j]:
                pair=(j,i)
                break
        assert pair is not None
    return counts,pair

def observations(n):
    # Indexed support and rotation-independent scalar outputs.
    abc=sorted(set(P(range(16))))
    words=list(product(abc,repeat=n))
    index={w:i for i,w in enumerate(words)}
    p=[index[F(w)] for w in words]
    assert sorted(p)==list(range(len(p)))
    out={'n':n,'full':16**n,'reduced':9**n}
    supports=[sum(int(bool(x))<<i for i,x in enumerate(w)) for w in words]
    for key,f in [('support',lambda x:x),('count',int.bit_count),('parity',lambda x:x.bit_count()%2)]:
        labels=[f(m) for m in supports]
        counts,pair=refine(labels,p)
        row={'stable_t':len(counts)-1,'stable_size':counts[-1],'sizes_by_last_t':counts}
        if pair:
            a,b=pair
            row['last_split']=[R.out(words[a]),R.out(words[b])]
            for t in range(len(counts)):
                assert (labels[a]!=labels[b])==(t==len(counts)-1)
                a,b=p[a],p[b]
        out[key]=row
    return out

def probe():
    rows=[]
    for z in range(16):
        row={'z':R.out([z]),'P':R.out(P((z,)))}
        for key,step in [('forward',F),('inverse',B)]:
            w=z,0,3
            words=[R.out(w)]
            for t in range(5):
                w=step(w)
                words.append(R.out(w))
            row[key]=dict(trajectory=words,bits=''.join(str(sum(x!='0' for x in s)%2) for s in words[2:]))
        rows.append(row)
    for k in ('forward','inverse'):
        assert all((r['P']==s['P'])==(r[k]['bits']==s[k]['bits']) for r,s in product(rows,repeat=2))
    return rows

if __name__=='__main__':
    data=dict(maps=maps(),line=line(),finite=audit(),probe=probe(),observations=[observations(n) for n in range(1,6)])
    print(json.dumps(data,indent=2))

"""Standalone replay using *only* the selected A and B0 as markers.

The low nibble is the physical mask. Bits 4 and 5 follow the selected A
and origin B0 respectively. No old code or trajectory IDs are imported.
"""
from functools import lru_cache
from collections import Counter
from itertools import product
from pathlib import Path
import csv,sys

N=16
A=16
B=32
FORWARD=(0,4,8,12,1,5,13,9,2,14,10,6,15,11,7,3)
BACKWARD=tuple(FORWARD.index(c) for c in range(16))
def mark(w,j):
    out=[]
    i=0
    need_origin=True
    for h in w:
        x=int(h,16)
        if x&5:
            if i==j:x|=A
            i+=1
        if x&10 and need_origin:
            x|=B
            need_origin=False
        out.append(x)
    assert not need_origin and j<i
    return bytes(out)

def visible(z):
    # Origin only. Neither marker is present in the compared strings.
    r=next(i for i,x in enumerate(z) if x&B)
    return bytes(x&15 for x in z[r:]+z[:r])

def rewrite(z):
    # Cut between two sites that cannot merge. Sweep disjoint blocks.
    if (z[-1]&15,z[0]&15) in ((1,2),(8,4)):
        z=z[-1:]+z[:-1]
    v=bytearray()
    i=0
    while i<len(z):
        x=z[i]
        m=x&15
        if m==3:
            v.extend((x&(A+1),x&(B+2)))
        elif m==12:
            v.extend((x&(B+8),x&(A+4)))
        elif i+1<len(z) and (m,z[i+1]&15) in ((1,2),(8,4)):
            i+=1
            v.append(x|z[i])
        else:v.append(x)
        i+=1
    return bytes(v)

def shift(z,s):
    # A moves by -s, B remains stationary.
    v=z[1:]+z[:1] if s==1 else z[-1:]+z[:-1]
    return bytes((x&(B+10))|(y&(A+5)) for x,y in zip(z,v))

def recolor(z,table):
    return bytes((x&48)|table[x&15] for x in z)

@lru_cache(maxsize=150000)
def step(z,s):
    if s==1:return recolor(shift(rewrite(z),1),FORWARD)
    return rewrite(shift(recolor(z,BACKWARD),-1))

def exchange(z):
    j=next(i for i,x in enumerate(z) if x&A)
    x=z[j]
    a=x&5
    b=(x&10)>>1
    assert a and b and a!=b
    return z[:j]+bytes([(x&48)|b|(a<<1)])+z[j+1:]

def check_local():
    # The next I cannot distinguish the two unequal co-located colors.
    tested=0
    for a,b,x,y in product((1,4,5),(1,4,5),range(16),range(16)):
        if a==b:continue
        z=bytes([x,A|B|a|(b<<1),y])
        assert exchange(rewrite(z))==rewrite(exchange(z))
        tested+=1
    assert tested==1536
    for n in range(1,4):
        for z in product(range(16),repeat=n):
            u=bytes(z)
            rot=lambda w:min(w[i:]+w[:i] for i in range(len(w)))
            for s in (1,-1):
                assert rot(step(step(u,s),-s))==rot(u)

@lru_cache(maxsize=65536)
def path(start,j,s,swaps):
    z=mark(start,j)
    out=[]
    for i in range(N):
        if s<0 and swaps>>i&1:z=exchange(z)
        z=step(z,s)
        if s>0 and swaps>>i&1:z=exchange(z)
        out.append(visible(z))
    return tuple(out)

def render(z):
    return ''.join(format(x,'X') for x in z)

def design():
    for pattern in ('7BC','46980'):
        for c in product((1,4,5),repeat=6):
            it=iter(c)
            vals=[int(x,16)for x in pattern]
            start=render([(next(it) if m&5 else 0)+(2*next(it) if m&10 else 0) for m in vals])
            for j in range(3):yield pattern,start,j
    for p,w in (('A','111111221212222222112121'),('B','111112111121222221222212')):
        for j in range(12):yield p,w,j

def replay(rate,inputs,out):
    expected={(s,t,p,w,j) for s,t in product((1,-1),(90600,90601)) for p,w,j in design()}
    assert len(expected)==17592
    paired={1:[],-1:[]}
    stats=Counter()
    with (inputs/f'sham_{rate}.csv').open() as f:
        for r in csv.DictReader(f):
            s,seed,j=map(int,[r['sign'],r['seed'],r['port']])
            p,w=r['pattern'],r['start']
            expected.remove((s,seed,p,w,j))
            m,n=int(r['r_bits'],16),int(r['control_r_bits'],16)
            assert max(m,n)<1<<N
            left,right=path(w,j,s,m),path(w,j,s,n)
            kw=next((k for k,(u,v) in enumerate(zip(left,right),1) if u!=v),0)
            kl=next((k for k,(u,v) in enumerate(zip(left,right),1) if len(u)!=len(v)),0)
            assert kw==int(r['word_k']) and kl==int(r['length_k'])
            # Compare the first swap mismatch only *after* finding a visible difference.
            assert kw==((m^n)&-(m^n)).bit_length()
            if kl:
                assert kw and kl-kw>=(2 if s>0 else 0)
                assert int(r['both_length'])==len(left[kl-1]) and int(r['other_length'])==len(right[kl-1])
            state='observed' if kl else 'censored' if kw else 'no_word'
            stats[state]+=1
            paired[s].append([rate,s,seed,p,w,j,kw or '',kl or '',state,kl-kw if kl else '',
                              N-kw if kw and not kl else '',
                              render(left[kw-1]) if kw else '',render(right[kw-1]) if kw else '',
                              r['both_length'],r['other_length']])
    assert not expected
    for s,key in ((1,'pos'),(-1,'neg')):
        with (out/f'pairs_{rate}_{key}.csv').open('w')as f:
            writer=csv.writer(f,lineterminator='\n')
            writer.writerow('rate sign seed pattern start port k_word k_length status delta censored_after both_word sham_word both_length sham_length'.split())
            writer.writerows(paired[s])
    print(rate,stats,path.cache_info(),flush=True)

if __name__=='__main__':
    assert __debug__
    out=Path(sys.argv[1])
    out.mkdir(parents=True,exist_ok=True)
    check_local()
    for rate in (1024,2048):replay(rate,Path(__file__).resolve().parent/'inputs',out)

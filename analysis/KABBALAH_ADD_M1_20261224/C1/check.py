#!/usr/bin/env python3
"""Operational dictionary for III.1–III.3 and appendices A/B of arXiv:2306.07121v2.

C_1 vertices have ONE BIT PER PORT. A name belongs to a VERTEX.
A particle tag is external bookkeeping. Local input below has no such tag.
T exchanges port bits. Step numbers and return times use n and r, never T.
No network, files, or aliases of the two-channel state space are required.
"""
from dataclasses import dataclass
from itertools import product
from pathlib import Path
from typing import Optional
import csv, json, argparse

@dataclass(frozen=True)
class Site:
    name: object
    a: Optional[int]  # None means zero. Even the integer 0 means occupied.
    b: Optional[int]
    @property
    def bits(self):
        return (int(self.a is not None), int(self.b is not None))

def child(x, side):
    if x[0]=='join':
        return x[1+side]
    return (x[0],x[1]+str(side))

def join(x,y):
    if x[0]!='join' and x[1].endswith('0') and y==(x[0],x[1][:-1]+'1'):
        return (x[0],x[1][:-1])
    return ('join',x,y)

def ring(word, tags=None):
    if not word or set(word)-set('0123'):
        raise ValueError('C_1 word in b-to-a order, digit = a_1 + 2 b_1')
    if tags is None:
        tags=list(range(len(word)))
    if len(tags)!=len(word) or len(set(tags))!=len(word) or None in tags:
        raise ValueError('use distinct external particle labels within each type')
    return [Site((i,''),tags[i] if int(d)&1 else None,tags[i] if int(d)&2 else None)
            for i,d in enumerate(word)]

def T(X):
    return [Site(x.name,x.b,x.a) for x in X]

def Q(X):
    # Diagram convention. New edge i -> i+1 retains the direction b -> a.
    return [Site(join(child(x.name,1),child(y.name,0)),y.a,x.b)
            for x,y in zip(X,X[1:]+X[:1])]

def I(X):
    out=[]
    for i,x in enumerate(X):
        y=X[(i+1)%len(X)]
        if x.bits==(1,1):
            out.extend((Site(child(x.name,0),x.a,None),Site(child(x.name,1),None,x.b)))
        elif x.bits==(1,0) and y.bits==(0,1):
            out.append(Site(join(x.name,y.name),x.a,y.b))
        elif not (x.bits==(0,1) and X[i-1].bits==(1,0)):
            out.append(x)
    return out

def F(X):
    return Q(I(X))

def physical(X):
    # Erase tags. This is the named state, still richer than a local detector.
    return [(x.name,x.bits) for x in X]

def signature(X):
    g={x.name:(x.a,x.b,y.name) for x,y in zip(X,X[1:]+X[:1])}
    if len(g)!=len(X):
        raise ValueError('vertex name collision')
    return g

def word(X):
    return ''.join(str(a+2*b) for a,b in (x.bits for x in X))

def untagged_step(w):
    # Independent bit-only implementation using digit 3 <-> adjacent 1,2.
    r=[]
    for i,d in enumerate(w):
        if d=='3':
            r.extend((1,2))
        elif d=='1' and w[(i+1)%len(w)]=='2':
            r.append(3)
        elif not (d=='2' and w[i-1]=='1'):
            r.append(int(d))
    return ''.join(str((r[i-1]&2)+(d&1)) for i,d in enumerate(r[1:]+r[:1],1))

def verify(ok,what):
    if not ok:
        raise ValueError(what)

def controls():
    cases=0
    for L in range(1,7):
        for ds in product('0123',repeat=L):
            w=''.join(ds)
            x=ring(w)
            transport=[Site(t.name,x[(i+1)%L].a,x[i-1].b) for i,t in enumerate(x)]
            verify(signature(Q(Q(x)))==signature(transport),('Q squared',w))
            verify(signature(I(I(x)))==signature(x),('I squared',w))
            verify(signature(I(T(Q(T(F(x))))))==signature(x),('inverse F',w))
            verify(word(F(x))==untagged_step(w),('erasure',w))
            verify(physical(F(x))==physical(F(ring(w,list(range(100,100+L))))),('tag change',w))
            verify(untagged_step(w+w)==untagged_step(w)*2,('repeat',w))
            cases+=1
    return cases

def run(copies,end):
    w='2330'*copies
    x=ring(w)
    alpha=1
    beta=x[alpha].b
    labels=[111+13*i for i in range(len(x))]
    other=ring(w,labels)
    rows=[]
    for n in range(end+1):
        verify('12' not in word(x)*2,('merger',n))
        verify(physical(x)==physical(other),('auxiliary tag dependence',n))
        i,= [i for i,v in enumerate(x) if v.a==alpha]
        v=x[i]
        verify(other[i].a==labels[alpha],('lost tag',n))
        # A radius-1 rooted observation (port order fixed) before I.
        near=''.join(word(x)[j%len(x)] for j in range(i-1,i+2))
        same=int(v.b==beta)
        verify(same==int(other[i].b==labels[beta]),('tag comparison',n))
        rows.append(dict(n=n,copies=copies,size=len(x),bits=word(x),local_bits=near,
                         encounter=v.bits[1],partner_tag=v.b,original_pair=same))
        x,other=F(x),F(other)
    return rows

def calculate(end=64):
    if end<56:
        raise ValueError('include step 56 to see three returns including step 0')
    first,second=run(1,end),run(2,end)
    for p,q in zip(first,second):
        verify(p['bits']*2==q['bits'],('projection',p['n']))
        verify(p['local_bits']==q['local_bits'],('different local input',p['n']))
        verify(p['encounter']==q['encounter'],('different timing',p['n']))
    differences=[p['n'] for p,q in zip(first,second) if p['original_pair']!=q['original_pair']]
    verify(differences[0]==5,'first different partner')
    verify((first[5]['partner_tag'],second[5]['partner_tag'])==(1,5),'which copy')
    records={}
    for rows in (first,second):
        w=rows[0]['bits']
        encounters=[r['n'] for r in rows if r['encounter']]
        pair=[r['n'] for r in rows if r['original_pair']]
        second_diff=[z-2*y+x for x,y,z in zip(pair,pair[1:],pair[2:])]
        na=sum(int(c)&1 for c in w)
        nb=sum((int(c)>>1)&1 for c in w)
        verify(len(second_diff)>0 and set(second_diff)=={na*nb},'pair second difference')
        verify(encounters[:7]==[0,1,3,5,8,12,16],'encounters')
        records[w]=dict(any_b=encounters,original_b=pair,
                        second_differences_on_original_b=second_diff,n_a=na,n_b=nb)
    return dict(through_n=end,rings=records,first_partner_disagreement=5,
                bit_history_distinguishes=False,partner_tags_external=True,
                name_observer='not inferred from bit histories'),first+second

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--out',type=Path)
    ap.add_argument('--end',type=int,default=64)
    args=ap.parse_args()
    result,trace=calculate(args.end)
    result['control_words']=controls()
    data=json.dumps(result,indent=2)+'\n'
    print(data,end='')
    if args.out:
        args.out.mkdir(parents=True,exist_ok=True)
        (args.out/'summary.json').write_text(data,encoding='utf-8')
        with (args.out/'trace.csv').open('w',encoding='utf-8',newline='') as f:
            w=csv.DictWriter(f,trace[0].keys(),lineterminator='\n')
            w.writeheader()
            w.writerows(trace)
if __name__=='__main__':
    main()

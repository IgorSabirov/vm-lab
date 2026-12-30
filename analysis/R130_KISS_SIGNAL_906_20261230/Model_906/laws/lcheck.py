#!/usr/bin/env python3
"""Exact observer audit for 09?6 blocks, lengths only. Run python3 -B lcheck.py."""
from pathlib import Path
from itertools import product, permutations
from collections import Counter
import csv
import json
import sys
HERE=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
sys.path.insert(0,str(HERE.parent/'source'))
import dense as D
import Hybrid_906 as H
D.law='G'
P=list(permutations((1,2,3)))
LAWS=list(product(P,repeat=4))
TRUE=((2,1,3),(2,1,3),(2,3,1),(2,3,1))
Z='679BDEF'
MODES=('positive','negative','both')
LIMIT=7
def sym(l):return l[0]==l[1] and l[2]==l[3]
def txt(l):return '.'.join(''.join(map(str,x)) for x in l)
def num(a,b):return (0,1,4,5)[a]+(0,2,8,10)[b]
def table(law):
    sa,sb,ca,cb=[(0,)+l for l in law]
    m=[0]*16
    for a,b in product(range(4),repeat=2):
        m[num(a,b)]=num((sa if b==0 else ca)[a], (sb if a==0 else cb)[b])
    assert len(set(m))==16
    return tuple(m),tuple(m.index(i) for i in range(16))
def word(zs):return ''.join('09'+s+'6' for s in zs)
def tostr(X):return ''.join('%X'%m for m,a,b in X)
def write(name,rows):
    with (HERE/name).open('w',encoding='utf8',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def states(w,sign,n):
    x=D.parse(w); u=H.named(tuple(int(c,16) for c in w))
    for i in range(n+1):
        assert H.cyclic(H.word(u))==H.cyclic(tuple(m for m,a,b in x))
        yield x
        x=D.step(x,sign)[1];u=(H.step if sign==1 else H.undo)(u)
def read(w):
    return [[len(x) for x in states(w,s,LIMIT)] for s in (1,-1)]
def I(x):
    if (x[-1],x[0]) in ((1,2),(8,4)):x=x[-1:]+x[:-1]
    y=[];i=0
    while i<len(x):
        u=x[i]
        if u==3:y.extend((1,2))
        elif u==12:y.extend((8,4))
        elif i+1<len(x) and ((u==1 and x[i+1]==2) or (u==8 and x[i+1]==4)):
            y.append(u+x[i+1]);i+=1
        else:y.append(u)
        i+=1
    return y
def advance(x,T,sign):
    if sign==1:
        y=I(x)
        return [T[0][(m&10)|(a&5)] for m,a in zip(y,y[1:]+y[:1])]
    y=[T[1][m] for m in x]
    return I([(m&10)|(a&5) for m,a in zip(y,y[-1:]+y[:-1])])
def depth(x,T,sign,record):
    for i in range(1,len(record)):
        x=advance(x,T,sign)
        if len(x)!=record[i]:return i-1
    return len(record)-1
def compatible(w,hidden,group):
    obs=read(w)
    candidates=[([int(c,16) for c in word(z)],''.join(z)) for z in hidden]
    rows=[]; survivors=[]; exact=[]
    for law in LAWS:
        t=table(law)
        best=[0,0,0]; witnesses=[None]*3
        for start,z in candidates:
            a=depth(start,t,1,obs[0]);b=depth(start,t,-1,obs[1])
            depths=[a,b,min(a,b)]
            for i,j in enumerate(depths):
                if j>=best[i]: best[i]=j; witnesses[i]=z
            if max(a,b)==LIMIT: exact.append(dict(group=group,law=txt(law),center=z,plus=a,minus=b,both=min(a,b)))
        if best[2]==LIMIT: survivors.append(law)
        rows.append(dict(group=group,law=txt(law),symmetric=int(sym(law)),positive=best[0],
                         negative=best[1],both=best[2],z_positive=witnesses[0],
                         z_negative=witnesses[1],z_both=witnesses[2]))
    return obs,rows,survivors,exact
def control():
    rows=[]
    seen=set()
    for z in Z:
        for s in (1,-1):
            for k,x in enumerate(states(word(z),s,3)):
                p=D.Q(D.I(x),1)
                seen.update(m for m,a,b in p)
                rows.append(dict(center=z,t=k*s,word=tostr(x),pre_L_next=tostr(p)))
    assert seen==set(range(16))-{3,4,5,8,10}
    write('coverage.csv',rows)
    return seen
def main():
    if not __debug__: raise RuntimeError('Run without -O')
    assert len(LAWS)==1296 and len(set(table(l)[0] for l in LAWS))==1296
    assert table(TRUE)[0]==tuple(H.local(i) for i in range(16))
    seen=control()
    rows=[]; counts=[]; results={}; final=[]
    for key,actual in [('one','F'),('two','69')]:
        hidden=list(product(Z,repeat=len(actual)))
        obs,r,left,exact=compatible(word(actual),hidden,key)
        rows.extend(r);final.extend(exact)
        results[key]={'observations':obs,'survivors':[txt(l) for l in left]}
        for n in range(LIMIT+1):
            for mode in MODES:
                kept=[v for v in r if v[mode]>=n]
                counts.append(dict(group=key,time=n,mode=mode,all_laws=len(kept),symmetric=sum(v['symmetric'] for v in kept)))
        if key=='one':
            expected=[l for l in LAWS if all(table(TRUE)[0][m]==table(l)[0][m] for m in seen)]
            assert len(expected)==4 and left==expected
            assert [v['all_laws'] for v in counts if v['group']==key and v['mode']=='both']==[1296,144,16,7,4,4,4,4]
        else:
            assert left==[TRUE]
            assert [v['all_laws'] for v in counts if v['group']==key and v['mode']=='both']==[1296,144,16,5,1,1,1,1]
        print(key,results[key])
    write('depths.csv',rows);write('counts.csv',counts);write('at_horizon.csv',final)
    examples=[]
    for law in expected:
        T=table(law)
        for seed in ('09660996','46','F'):
            for s in (1,-1):
                x=[int(c,16) for c in seed]
                for t,ref in enumerate(states(seed,s,LIMIT)):
                    if law==TRUE: assert H.cyclic(tuple(x))==H.cyclic(tuple(m for m,a,b in ref))
                    examples.append(dict(law=txt(law),seed=seed,time=t*s,word=''.join('%X'%m for m in x),length=len(x)))
                    x=advance(x,T,s)
    write('prediction.csv',examples)
    (HERE/'summary.json').write_text(json.dumps(results,indent=2)+'\n')
if __name__=='__main__':main()

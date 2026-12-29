"""Enumerate every comparable cyclic reordering on the lower no-12 alphabet up to n=4.
No orbit-specific anchors, periods or target coefficients. Python 3.12+.
"""
from collections import defaultdict
from itertools import product,combinations
from fractions import Fraction
import sys,csv
from pathlib import Path
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE.parent/'split_release'/'laws'))
import induct as I
import dense
if not __debug__:raise RuntimeError('Do not turn assertions off')
def groups(ns=range(1,5)):
    by_hist=defaultdict(list)
    for n in ns:
        for z in map(''.join,product('0123',repeat=n)):
            if set(z).isdisjoint('13') or set(z).isdisjoint('23') or '12'in z*2:continue
            if min(z[i:]+z[:i] for i in range(n))!=z:continue
            by_hist[''.join(sorted(z))].append(z)
    return {h:v for h,v in sorted(by_hist.items(),key=lambda a:(len(a[0]),a[0])) if len(v)>1}
def primitive(z):
    return all(z!=z[i:]+z[:i] for i in range(1,len(z)))
def canon(y):
    i=next(i for i,v in enumerate(y)if v[2]==0)
    return y[i:]+y[:i]
def check_dense(z,s,p,seq):
    v=dense.parse(z)
    for i in range(min(96,len(seq))):
        if i==0:t=0
        while t<seq[i][0]:
            v=dense.step(v,s)[1];t+=1
        u=canon(dense.step(v,s)[0]);N=len(u);aa={};bb={}
        for j,(m,a,b) in enumerate(u):
            if a is not None:aa[a]=((j*s)%N,(m&1)+(m>>1&2))
            if b is not None:bb[b]=((j*s)%N,(m>>1&1)+(m>>2&2))
        xc=[aa[a] for a in range(p)]+[bb[b] for b in range(len(bb))]
        assert (N,tuple(j for j,c in xc),tuple(c for j,c in xc))==seq[i][1]
def find(z,s,limit=12000):
    p,x=I.start(z,s);t=0
    keys={};seq=[];letters=[]
    for i in range(limit):
        n,y,c=x
        xt=tuple((j,k,(a-b)%n) for j,a in enumerate(y[:p]) for k,b in enumerate(y[p:]) if (a-b)%n in (0,1))
        key=(n%2,tuple(j%2 for j in y),c,xt,tuple(sorted(range(len(y)),key=y.__getitem__)),tuple(letters[-12:]))
        if key in keys:
            idx=keys[key];tx,x0=seq[idx];b,v,cc=x0
            if x==x0:
                # Exact period of the tagged word up to rotation. Check from start.
                initial=w=dense.parse(z)
                for k in range(t-tx):
                    w=dense.step(w,s)[1]
                    if k<t-tx-1:assert canon(w)!=canon(initial)
                assert canon(w)==canon(initial)
                check_dense(z,s,p,seq)
                return ('period', t-tx, idx,tx,i-idx,0,t-tx,0,'')
            if 2*idx>=i and n>b:
                a,u,ca=seq[2*idx-i][1]
                if c==ca and n+a==2*b and all(y[j]+u[j]==2*v[j] for j in range(len(u))):
                    try:r=I.prove(x0,x,i-idx,p,s)
                    except AssertionError:pass
                    else:
                        assert r['duration0']==t-tx
                        g=r['delta_L'];d=r['duration_slope']
                        if d:
                            h=r['passages_per_pair']
                            assert Fraction(g*g,d)==Fraction(d,h*h)
                            val=('root',Fraction(g*g,d))
                        else:
                            h=''
                            val=('linear',Fraction(g,t-tx))
                        check_dense(z,s,p,seq)
                        return (*val,idx,tx,i-idx,g,t-tx,d,h)
        keys[key]=i
        dt,xx,C=I.tick(x,p,s)
        letters.append(tuple(C));seq.append((t,x))
        t+=dt;x=xx
    raise RuntimeError((z,s,dense.law,limit))
def run(dst):
    dst.mkdir(exist_ok=True,parents=True)
    wanted=groups()
    names='FYVXSG'
    print(len(wanted),'histograms',sum(map(len,wanted.values())),'words',sum(len(list(combinations(v,2))) for v in wanted.values()),'pairs')
    res={}
    with (dst/'laws.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('law sign histogram word primitive p q regime value start_index anchor blocks g b d h'.split())
        for law in names:
            I.setlaw(law)
            for s in [1,-1]:
                for h,v in wanted.items():
                    for z in v:
                        result=find(z,s)
                        p=h.count('1')+h.count('3');q=h.count('2')+h.count('3')
                        res[law,s,z]=result[:2]
                        w.writerow([law,s,h,z,int(primitive(z)),p,q,*result])
                print(law,s,len(res),flush=True)
    with (dst/'pairs.csv').open('w')as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('law sign primitive pairs regime_change root_root different_kappa linear_linear different_v period_period different_period'.split())
        for law in names:
            for s in [1,-1]:
                for prim in [0,1]:
                    cnt=[0]*8
                    for h,v in wanted.items():
                        for a,b in combinations(v,2):
                            if prim and not (primitive(a) and primitive(b)):continue
                            r1,k1=res[law,s,a];r2,k2=res[law,s,b]
                            cnt[0]+=1
                            if r1!=r2:cnt[1]+=1
                            else:
                                j={'root':2,'linear':4,'period':6}[r1]
                                cnt[j]+=1;cnt[j+1]+=k1!=k2
                    assert cnt[0]==sum(cnt[i] for i in [1,2,4,6])
                    w.writerow([law,s,prim,*cnt])
    with (dst/'orders.csv').open('w')as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['histogram','word','primitive','sign',*names])
        for h,v in wanted.items():
            for z in v:
                for s in [1,-1]:
                    cols=[]
                    for law in names:
                        regime,k=res[law,s,z]
                        cols.append({'root':'','linear':'v=','period':'T='}[regime]+str(k))
                    w.writerow([h,z,int(primitive(z)),s,*cols])
    # One selected histogram at length five, completely enumerated.
    hist='00123'
    more=groups([5])[hist]
    assert len(more)==9 and all(primitive(z) for z in more)
    with (dst/'length5.csv').open('w')as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('law sign histogram word primitive p q regime value start_index anchor blocks g b d h'.split())
        for law in 'FX':
            I.setlaw(law)
            for z in more:
                result=find(z,1)
                w.writerow([law,1,hist,z,1,2,2,*result])
    print('18 further branches with histogram 00123')
if __name__=='__main__':run(Path(sys.argv[1]) if len(sys.argv)>1 else BASE/'test')

"""Independent small-word validation of the two observation cuts. Python 3.10+, no packages."""
from itertools import product
from collections import Counter,defaultdict
from csv import DictWriter
import sys
if not __debug__:raise RuntimeError('assertions required')
class Rule:
    def __init__(self,r,s):
        self.r,self.s=r,s
        self.solo='0213' if r in 'XSG' else '0123'
        self.joint={'F':'0123','X':'0123','S':'0213','Y':'0213','G':'0231','V':'0231'}[r]
        if s==-1 and r in 'GV': self.joint='0312'
    def transform(self,w): # L after Q forward, inverse L before inverse Q backward.
        def l(w):
            out=[]
            for a,b in w:
                f=self.joint if a and b else self.solo
                out.append(tuple((c[0],int(f[c[1]])) if c else () for c in (a,b)))
            return out
        def q(w):
            return [(w[(i+self.s)%len(w)][0],b) for i,(a,b) in enumerate(w)]
        return l(q(w)) if self.s==1 else q(l(w))
def parse(w):
    out=[];p=q=0
    for m in w:
        a=(m&1)+((m&4)>>1);b=((m&2)>>1)+((m&8)>>2)
        out.append(((p,a) if a else (),(q,b) if b else ()))
        p+=int(a>0);q+=int(b>0)
    return out,p,q
def act(w,s):
    i=0;out=[];ev={}
    def test(z):
        (a,b),(c,d)=z
        if a and d and not b and not c and a[1]==d[1]==1:return (a,d)
        if b and c and not a and not d and b[1]==c[1]==2:return (c,b)
    if test([w[-1],w[0]]):w=[w[-1]]+w[:-1]
    incoming=2 if s==1 else 1
    while i<len(w):
        a,b=w[i]; z=test(w[i:i+2]) if i+1<len(w) else None
        if z:
            a,b=z; out.append(z); i+=2
            ev[a[0],b[0]]='M' if a[1]==incoming else 'm'
            continue
        if a and b:
            kind='n'
            if a[1]==b[1] in (1,2):
                kind='H' if a[1]==incoming else 'o'
                out.extend([(a,()),((),b)][::1 if a[1]==1 else -1])
            else:out.append((a,b))
            ev[a[0],b[0]]=kind
        else:out.append((a,b))
        i+=1
    return out,ev
def T(w):return {(a[0],b[0]) for a,b in w if a and b}
def test_word(word,R,horizon,c):
    z,p,q=parse(word)
    no_trap=(R.s==1 and R.r in 'YVSG') or (R.s==-1 and R.r in 'XSG')
    no_out=R.s==1 and R.r in 'YV' or R.s==-1 and R.r=='X'
    times=[];O=[];H=[];ax=[];bx=[];aa={};bb={};pairs=defaultdict(list);prev={}
    for t in range(horizon):
        w=R.transform(z) if R.s==-1 else z
        y,e=act(w,R.s);back,rev=act(y,-R.s)
        z=y if R.s==-1 else R.transform(y)
        tin,tout=T(w),T(y)
        es={ab for ab in e if e[ab] in 'onM'}
        assert es=={ab for ab in rev if rev[ab] in 'onM'}
        v=Counter(e.values());c.update(v);c['steps']+=1
        assert len(z)-len(w)==len(tin)-len(tout)
        assert len(tin)-len(es)==v['H']-v['M']
        assert len(es)-len(tout)==v['o']-v['m']
        if t and no_out:
            assert all(prev.get(ab)=='m' for ab,u in e.items() if u=='m')
        if no_trap:
            for ab,u in prev.items():
                if u=='H':
                    assert e.get(ab)==('n' if R.s==1 and R.r in 'VG' else 'o')
            for (a,b),u in e.items():
                if u=='m':
                    if a in aa or b in bb:
                        assert aa[a]==bb[b] and not no_out and times[aa[a]]==t-1
                        O[aa[a]]-=1
                    continue
                if u=='H':continue
                j=len(times);times.append(t);ax.append(None);bx.append(None)
                H.append(int(prev.get((a,b))=='H')-int(u=='M'));O.append(int(u=='o'))
                pairs[a,b].append(j)
                if a in aa:ax[aa[a]]=j
                if b in bb:bx[bb[b]]=j
                aa[a]=bb[b]=j
        prev=e
    if not no_trap:return
    tile={}
    for i in range(len(times)):
        r,s=ax[i],bx[i]
        if r is None or s is None:continue
        j=bx[r];assert j==ax[s]
        if j is None:continue
        assert times[j]-times[r]-times[s]+times[i]==O[i]+H[j], (word,R.r,R.s,i,j)
        tile[i]=O[i]+H[j];c['tiles']+=1
    for arr in pairs.values():
        for i,j,k in zip(arr,arr[1:],arr[2:]):
            x=i;d=0
            for _ in range(p):
                y=x
                for _ in range(q):
                    d+=tile[y];y=ax[y]
                x=bx[x]
            assert x==j and times[k]-2*times[j]+times[i]==d
            c['triples']+=1
if __name__=='__main__':
    fields=['law','direction','words','steps','H','M','o','m','n','tiles','triples']
    out=DictWriter(sys.stdout,fieldnames=fields,lineterminator='\n');out.writeheader()
    for r,s in product('FYVXSG',(1,-1)):
        R=Rule(r,s);c=Counter()
        for L in range(1,4):
            for w in product(range(16),repeat=L):
                test_word(w,R,20,c)
                c['words']+=1
        out.writerow(dict(law=r,direction=s,**{k:c[k] for k in fields[2:]}))

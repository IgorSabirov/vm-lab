"""Autonomous directed-edge projection, plus single-tick diagnostic. No vertex names here."""
import itertools,collections,sys
from pathlib import Path
def decode(w): return bytes(int(c,16) for c in w)
def show(w): return ''.join(format(c,'x') for c in w)
def cyc(x):return min(x[j:]+x[:j] for j in range(len(x)))
def cap(x):
    a=collections.Counter(s&5 for s in x)
    b=collections.Counter(s&10 for s in x)
    return a[1]*b[2],a[4]*b[8]
def vals(x):
    y=x+x[:1]
    return (x.count(3),y.count(bytes([1,2])),x.count(12),y.count(bytes([8,4])))
def step(x,skip=''):
    y=bytearray()
    n=len(x)
    for i,s in enumerate(x):
        t=x[(i+1)%n]
        if s==3 and 's' not in skip:y.append(0)
        if s==12 and 'p' not in skip:y.append(12)
        if s==1 and t==2 and 'm' not in skip or s==8 and t==4 and 'q' not in skip:continue
        b=s&10
        a=t&5
        if s==12 and 'p' not in skip:b=0
        if t==12 and 'p' not in skip:a=0
        if 'q' not in skip:
            if s==4 and x[i-1]==8:b=8
            if t==8 and x[(i+2)%n]==4:a=4
        y.append(a|b)
    return bytes(y)
def cert(x):
    if 12 not in x:return False
    r=x.index(12)
    b=False
    for s in x[r+1:]+x[:r]:
        if s==12:b=False;continue
        if s&10:b=True
        if b and s&5:return False
    return True
def fate(x,T=40):
    seen={};history=[]
    for j in range(T+1):
        y=cyc(x)
        s,m,p,q=vals(y)
        pts=(int(s+m>0),int(p+q>0),int(s+p>0),int(m+q>0))
        if cert(y) or not any(cap(y)):
            return pts,history,show(y),'seg' if p else 'null'
        if y in seen:
            return tuple(map(max,zip(*(z[1] for z in history[seen[y]:])))),history,show(y),'cycle'
        seen[y]=j;history.append((show(y),pts,vals(y)))
        x=step(x)
    return None,history,'','?'
def main():
    for n in range(1,6):
        hist=collections.Counter()
        for w in itertools.product(range(16),repeat=n):
            x=bytes(w)
            if min(cap(x))==0 or cyc(x)!=x:continue
            s,m,p,q=vals(x)
            base,h,y,f=fate(x)
            hist[str(base),f]+=1
            if not base:continue
            for a,b,evt in [(1,0,'pq'),(2,3,'sp'),(0,1,'sm'),(3,2,'mq')]:
                if not (base[a] and not base[b]):continue
                on=(s+m,p+q,s+p,m+q)
                if not on[a] or not on[b]:continue
                alt,hh,z,g=fate(step(x,evt))
                if alt and alt[b]:
                    key=(evt,'k',alt)
                    hist[key]+=1
                    if hist[key]==1:print('case',show(x),evt,base,h,y,f,alt,hh,z,g)
        print(n,hist,flush=True)
if __name__=='__main__':main()

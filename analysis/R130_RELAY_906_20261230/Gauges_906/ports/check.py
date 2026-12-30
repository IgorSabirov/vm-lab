"""Exact enumeration of three one-bit recorders on the G dynamics."""
import dense,sys,csv
from itertools import product
from pathlib import Path
from collections import Counter,defaultdict
dense.law='G'
def sample(z):
    return sum((1<<i) for m,i,j in z if m&6==6)
def event(z,s):
    v=[0]*3
    for k,(m,i,j) in enumerate(z):
        w,u,b=z[(k+1)%len(z)]
        if i!=None and j!=None and m!=(12 if s>0 else 3):
            a=(m&1)+(m>>1&2);c=(m>>1&1)+(m>>2&2)
            v[i]=1+3*(a-1)+c-1
        if s>0 and (m,w)==(8,4):v[u]=5
        if s<0 and (m,w)==(1,2):v[i]=1
    return tuple(v)
def trace(w,s,H):
    z=dense.parse(w);states=[];stream=[];events=[]
    for _ in range(H):
        x=z
        a,z=dense.step(z,s)
        sig=sample(a)
        assert sample(dense.I(a))==sig
        assert sig==sample(x if s>0 else z)
        stream.append(sig);events.append(event(a,s))
        states.append(z)
    return tuple(stream),tuple(events),states
def pack(z):
    v=0
    for j,x in enumerate(z):v+=x<<(3*j)
    return v
def bitstreams(a):
    v=[0]*9
    for j,row in enumerate(a):
        for i,b in enumerate(row):
            if b:v[b-1]|=1<<(3*j+i)
    return v
def col(m):return (m&1)+(m>>1&2),(m>>1&1)+(m>>2&2)
def balanced(w):return all(sorted(x)==[1,2,3] for x in zip(*(col(int(a,16))for a in w)))
def write(name,h,r):
    with (dest/(name+'.csv')).open('w')as f:
        p=csv.writer(f,lineterminator='\n');p.writerow(h.split());p.writerows(r)
def measure(series,n,k,mode):
    z=defaultdict(list)
    for w,(u,v)in series.items():
        if n==36 and not balanced(w):continue
        a=() if mode=='-'else u[:k];b=() if mode=='+'else v[:k]
        z[a,b].append(w)
    assert sum(map(len,z.values()))==n
    return z
if __name__=='__main__':
    dest=Path(sys.argv[1]);dest.mkdir(exist_ok=True)
    words=[''.join(w)for w in product('3679BCDEF',repeat=3)]
    assert len(words)==729 and sum(map(balanced,words))==36
    events=[];series={};rows=[]
    for w in words:
        a,b=[trace(w,s,32)for s in [1,-1]]
        series[w]=a[0],b[0]
        stream=bitstreams(a[1]+b[1]);events.append(stream)
        assert sum(stream[i]for i in [3,5,6,8])==pack(a[0]+b[0])
        rows.append([w,int(balanced(w)),*[''.join(map(str,v))for v in series[w]]])
    write('records','w balanced plus minus',rows)
    counts=[]
    for q in range(512):
        ids=[i for i in range(9)if q>>i&1]
        z=[sum(a[i]for i in ids)for a in events]
        n1=len(set(x&((1<<96)-1)for x in z));n2=len(set(x>>96 for x in z));n3=len(set(z))
        counts.append([q,n1,n2,n3])
    assert [r[0]for r in counts if r[-1]==729]==[121,151,360,390]
    write('functions','q plus minus both',counts)
    stats=[];marg=[]
    for n,targets in [(36,[5,5,2]),(729,[10,8,5])]:
        for mode,h in zip(['+','-','both'],targets):
            for k in range(1,h+1):
                d=measure(series,n,k,mode)
                assert (len(d)==n)==(k==h)
                stats.append([n,mode,k,len(d),sum(len(v)==1 for v in d.values()),max(map(len,d.values())),next((' '.join(v[:2])for v in d.values()if len(v)>1),'')])
            print(stats[-1])
            # Once only the identified word is known, follow the future and the past.
            for (u,v),(w,)in d.items():
                for s in (1,-1):
                    replay=trace(w,s,64)[0]
                    assert replay[:32]==series[w][s<0]
                    assert replay[:len(u if s>0 else v)]==(u if s>0 else v)
    write('depth','pool ray h classes unique largest witness',stats)
    for i in range(3):
        for n in [36,729]:
            subset={w:tuple(tuple(c&~(1<<i)for c in seq)for seq in data)for w,data in series.items()}
            d=measure(subset,n,32,'both')
            marg.append([i,n,len(d),sum(len(a)==1 for a in d.values()),next((' '.join(v[:2])for v in d.values()if len(v)>1),'')])
    write('omitted','removed pool classes unique witness',marg)

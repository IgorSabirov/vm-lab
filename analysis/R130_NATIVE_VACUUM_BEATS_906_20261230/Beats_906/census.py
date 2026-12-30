"""All cyclic one-port and A+B sectors, horizon 2n plus a separate orbit test."""
from laws import *
import concurrent.futures as cf
from collections import Counter
def label(z):
    n,d,a,b=z
    if a*b==0:return 'single', (1 if a+b==3 else 2)
    if a!=b:return 'distinct', (3 if n%2 else 2)*n
    if a==3 or (a==1 and d in (0,n-1)):h=n
    elif d==0:h=n+1
    else:h=n+(1 if (d+a)%2==0 else -1)
    assert h>0
    return ('escape',0) if h%2 else ('cycle',3*h)
def trace(z,s,T):
    n,d,a,b=z
    w=z; seen={z}; first=plus=minus=back=0
    a0=d;b0=0
    locks1={-1,1};locks2={-1,1}
    for t in range(1,T+1):
        prev=w;w,e=shift(w,s)
        assert shift(w,-s)==(prev,-e),(prev,w,e)
        assert bool(w[2])==bool(a) and bool(w[3])==bool(b)
        if e:
            if not first:first=t
            plus+=e>0;minus+=e<0
        if not first and (locks1 or locks2):
            if a:a0=(a0-(s>0))%n
            if b:b0=(b0-(s<0))%n
            if a and b:assert w[1]==(a0-b0)%n
            def rot(r):
                return w[2:]==(a,b) and (not a or (a0+t//2-d-r)%n==0) and (not b or (b0+t//2-r)%n==0)
            locks1={v for v in locks1 if rot(v*t)}
            if t%2==0:locks2={v for v in locks2 if rot(v*(t//2))}
        if w==z and not back:back=t
        seen.add(w)
    def tag(q):return 'NA' if first else ('both' if len(q)==2 else ('none' if not q else str(next(iter(q)))))
    return (first,plus,minus,w[0],back,tag(locks1),tag(locks2)),seen
def scan(n):
    rows=[];meta=[];diff=Counter()
    keep=dict()
    for k,z in selected(n):keep.setdefault(z,[]).append(k)
    for z in words(n):
        _,d,a,b=z;typ,per=label(z)
        samples=[]
        for s in (1,-1):
            rec,window=trace(z,s,2*n);samples.append((rec,window))
            first,pl,mi,last,ret,one,two=rec
            assert bool(first)==(a==b),(n,z,rec)
            assert ret==(per if per<=2*n else 0),(z,s,per,rec)
            if typ=='single':assert two!='none'
            if typ=='distinct':assert two=='none'
            for k in keep.get(z,()):
                assert first==predicted(n,k,s)
                meta.append([k,n,family(n),s,first*s,pl,mi,last,one,two,typ,per])
        # Separate check of the analytically predicted orbit, beyond the registered window.
        if per:
            for s in (-1,1):
                w=z
                for tick in range(1,per+1):
                    w,e=shift(w,s)
                    if w==z:break
                assert w==z and tick==per,(z,per,tick)
        else:
            # Exact parity and indicator preserved over both incident edges.
            assert all(label(shift(z,s)[0])[0]=='escape' for s in (-1,1))
        (p,wp),(m,wm)=samples
        diff[typ,int(wp==wm)]+=1
        rows.append([n,d,a,b,typ,per,*p,*m,int(wp==wm)])
    assert len(rows)==9*n+6
    return rows,meta,diff
def chains():
    rows=[]
    for n in range(1,130):
        x=(n,0,1,1)
        if n%2:
            for t in range(1,2*n+4):
                x,_=shift(x,1)
                if x==(n+2,0,1,1):break
            assert t==2*n+3 and x==(n+2,0,1,1)
            rows.append(['X',n,1,t,'X',n+2])
        else:
            w=(n,1,2,2)
            for t in range(1,n+1):
                w,_=shift(w,-1)
                if w==(n+2,1,2,2):break
            assert t==n and w==(n+2,1,2,2)
            rows.append(['W',n,-1,t,'W',n+2])
    write('links.csv','state n sign duration target m',rows)
if __name__=='__main__':
    assert __debug__
    chains()
    with cf.ProcessPoolExecutor(5)as pool:groups=list(pool.map(scan,range(1,129)))
    rows=[r for w,k,d in groups for r in w];meta=[r for w,k,d in groups for r in k]
    write('sectors.csv','n d A B type period first_p split_p merge_p end_p ret_p tick_p pair_p first_m split_m merge_m end_m ret_m tick_m pair_m windows_equal',rows)
    write('labels.csv','family n parity sign first_signed splits merges end_n tick_shift pair_shift type period',meta)
    print('sectors',len(rows),'labels',len(meta),'windows',sum((d for w,k,d in groups),Counter()))
    print('directional steps',sum(4*r[0] for r in rows))

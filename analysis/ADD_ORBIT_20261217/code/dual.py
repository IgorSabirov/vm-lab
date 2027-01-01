from pathlib import Path
import csv,sys,itertools
from collections import defaultdict,Counter
from model import r
root=Path(sys.argv[1])/'extra'
if len(sys.argv)>2:
    root.mkdir(exist_ok=True)
    with (root/'seeds').open('w') as f:
        s=0
        for n in range(3,9):
            for i in itertools.product('069f',repeat=n):
                x=''.join(i)
                if '6' in x and '9' in x and x==min(x[i:]+x[:i] for i in range(n)):
                    print('x'+str(s),'X',x,64,0,file=f);s+=1
    sys.exit(0)
with (root/'traces.csv').open('w',newline='') as out,(root/'witness.csv').open('w',newline='') as g:
    w=csv.writer(out);w.writerow('id hex length positive negative zero local winding'.split())
    wr=csv.writer(g);wr.writerow('id i j t0 t1 t2 w1 w2 gap1 gap2 D2'.split())
    f=csv.reader((root/'events.csv').open());next(f)
    groups=itertools.groupby(f,lambda a:a[0]);key,lines=next(groups,(None,None))
    summary=Counter()
    for line in (root/'seeds').read_text().splitlines():
        idx,_,x,T,_=line.split()
        z=r.named(tuple(int(a,16) for a in x))
        assert r.equal(r.interact(r.r2(z),(1,-1)),z)
        l=defaultdict(list)
        if key==idx:
            for _,s,t,i,j,d,_,_ in lines:
                assert t!='0'
                l[int(i),int(j)].append((int(s)*int(t),int(d)))
            key,lines=next(groups,(None,None))
        h=Counter();local=wind=0
        for ij,v in sorted(l.items()):
            v.sort()
            for (t,p),(u,q) in zip(v,v[1:]):
                if p!=q:wind+=1
                else:local+=1
            for (t,p),(u,q),(v0,k) in zip(v,v[1:],v[2:]):
                if p!=q and q!=k:
                    a=v0-2*u+t;h[a]+=1
                    if idx=='x62':wr.writerow([idx,*ij,t,u,v0,abs(q-p),abs(k-q),u-t,v0-u,a])
        assert all(h[v]==h[-v] for v in h)
        pos=sum(c for v,c in h.items() if v>0)
        summary['paired' if pos else 'flat' if h else 'none']+=1
        summary['plus']+=pos;summary['minus']+=pos;summary['zero']+=h[0]
        w.writerow([idx,x,len(x),pos,pos,h[0],local,wind])
    assert key is None
print(summary)

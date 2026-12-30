"""No balance restriction on the competing assignments. Both ports occupied at all three sites."""
from clocks import *
def mirror(w):
    return ''.join(format(verify.m(b,a),'X')for a,b in reversed(verify.parse(w)))
def pairtimes(w,s,h=8):
    z=dense.parse(w);events=[];full=[]
    for t in range(1300):
        y,z=dense.step(z,s)
        hit=tuple((i,j)for i,j,*_ in marks(y,s))
        if len(full)<8:full.append(hit)
        if (1,0)in hit:events.append(t)
        if len(events)==h and len(full)==8:return events,full
    raise ValueError(w)
def two(x,y):

    assert rot(mirror(x))==rot(y)
    for s in (1,-1):
        z,v=map(dense.parse,(x,y))
        for j in range(160):
            assert rot(mirror(cut(z)))==rot(cut(v))
            _,z=dense.step(z,s);_,v=dense.step(v,s)
            if j<20:assert sig(z)==sig(v)
if __name__=='__main__':
    target=Path(sys.argv[1]);series={}
    for w in words:
        for s in (1,-1):series[w,s]=pairtimes(w,s)
    assert len(words)==729
    for x,y in [('6BD','E79'),('18052E','1A042D')]:two(x,y)
    with (target/'mirror.csv').open('w')as o:
        r=csv.writer(o,lineterminator='\n')
        r.writerow('target sign metric k marks candidates third_A third_B initial_A initial_B'.split())
        for w in ('6BD','E79'):
            for name,ss in [('+',[1]),('-' ,[-1]),('both',[1,-1])]:
                for field in (0,1):
                    for k in range(1,9):
                        def read(x):return [series[x,s][field][:k]for s in ss]
                        options=[x for x in words if read(x)==read(w)]
                        tags=[tagged(dense.parse(x)) for x in options]

                        def restrict(a):
                            return ''.join(next(iter(h)) if len(h)==1 else '?'for h in map(set,zip(*(p[a]for p in tags))))
                        def third(a):
                            return ''.join(u if u=='?' else str(int(u=='3'))for u in ['3'if h=={'3'} else '?'if '3'in h else '0' for h in map(set,zip(*(p[a]for p in tags)))])
                        marks1=' / '.join(' '.join(map(str,l)) for l in read(w))
                        r.writerow([w,name,'single'if field==0 else 'network',k,marks1,len(options),third(0),third(1),restrict(0),restrict(1)])
    print('Mirror tests passed')
    import itertools
    keys=list(itertools.product(range(3),repeat=2))
    with (target/'two.csv').open('w')as o:
        r=csv.writer(o,lineterminator='\n');r.writerow('target left right signs depth candidates finalists'.split())
        for w in ('6BD','E79'):
            v=mirror(w)
            for i,j in keys:
                h=(i+j)%3
                x=v[2-h:]+v[:2-h]
                assert x!=w
                for s in (1,-1):
                    assert [int((i,j)in z)for z in series[w,s][1]]==[int((i,j)in z)for z in series[x,s][1]]
            for p,q in itertools.combinations(keys,2):
                for name,ss in [('+',[1]),('-' ,[-1]),('both',[1,-1])]:
                    options=words
                    for k in range(1,9):
                        def read(x):return [(p in series[x,s][1][k-1],q in series[x,s][1][k-1])for s in ss]
                        ans=read(w)
                        options=[x for x in options if read(x)==ans]
                        if len(options)==1:break
                    r.writerow([w,'%d%d'%p,'%d%d'%q,name,k,len(options),' '.join(options)])

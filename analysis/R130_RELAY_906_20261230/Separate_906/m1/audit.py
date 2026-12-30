from all36 import *
here=Path(__file__).resolve().parent
root=Path(sys.argv[1])
def rows(path):return list(csv.DictReader(open(path)))
def take(name):
    a,b=rows(root/name),rows(here/name)
    for x,y in zip(a,b,strict=True):
        assert all(abs(float(x[k])-float(y[k]))<2e-11 if k.endswith('_s') else x[k]==y[k] for k in y)
    return a
full=take('full.csv')
fine=take('fine.csv')
with open(root/'accuracy.csv','w')as f:
    z=csv.writer(f,lineterminator='\n')
    z.writerow('ray groups pairs quartets within_s direct_shift_s shift_fine_s min_gap_s'.split())
    for s in ('1','-1'):
        g=defaultdict(list);err=0
        for x in full:
            if x['ray']==s:
                assert canonical(x['seed'])==x['orbit']
                g[x['orbit']].append(float(x['shift_s']))
                err=max(err,abs(float(x['direct_s'])-float(x['shift_s'])))
        ref={x['orbit']:float(x['fine_s'])for x in fine if x['ray']==s}
        assert len(g)==len(ref)==12
        sizes=list(map(len,g.values()))
        assert sizes.count(2)==sizes.count(4)==6
        delta=max(abs(t-ref[h])for h,ts in g.items()for t in ts)
        span=max(max(ts)-min(ts)for ts in g.values())
        gap=min(abs(t-u) for h,ts in g.items()for h2,us in g.items()if h2!=h for t in ts for u in us)
        assert max(span,err,delta)<2e-11 and gap>3e-10
        z.writerow([s,len(g),6,6,span,err,delta,gap])

from independent import *
import importlib.util,tempfile
def get_engine():
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)/'engine.py';p.write_bytes(blob('ADD_Nash','ring.py'))
        spec=importlib.util.spec_from_file_location('engine',p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
        return m
r=get_engine()
def gen(n):
    # Normalize unique bits 2 and 8 in each component before shifting B.
    for a,b in itertools.product(itertools.combinations(range(n),2),repeat=2):
        A=r.tagged(''.join('%x'%(2*(j==0)+(j in a)) for j in range(n)))
        B=r.tagged(''.join('%x'%(8*(j==0)+4*(j in b)) for j in range(n)))
        for k in range(n):yield tuple(tuple(sorted(v+w)) for v,w in zip(A,r.rotate(B,k)))
def run(n):
    keys={};log=[];count=collections.Counter()
    for z in gen(n):
        start=r.canonical(z);h=None;active=set()
        for i,(state,e,_) in enumerate(r.evolve(z,n*2,1),1):
            for _,pair in e:active.update(pair)
            if i%2==0 and r.canonical(state)==start:
                h=i//2;break
        if h is None:count['censored']+=1;continue
        if len(active)<6:count['inactive']+=1;continue
        a,ya,v=r.check(z,h,1);b,yb,w=r.check(z,h,-1)
        assert (ya,v)==(yb,w)
        g=r.components(z,a);assert len(g)==2
        key=(h,tuple(r.history(a,g)),tuple(r.history(b,g)))
        sid=keys.setdefault(key,len(keys))
        s=r.code(z);vals=[]
        for sign in (1,-1):
            pairs=[groups(x) for x in states(s,h,sign)]
            vals.append((F(sum(A==B for A,B in pairs),h),sum(F(len(A&B),len(A|B)) for A,B in pairs)/h))
        assert vals[0]==vals[1]
        C,J=vals[0]
        log.append(dict(n=n,word=s,h=h,profile=sid,C=str(C),J=str(J),return_2h=v))
        count['accepted']+=1
    total=n*math.comb(n,2)**2;assert sum(count.values())==total
    print(n,total,count,flush=True)
    summary=dict(n=n,total=total,**count,returned=sum(q['return_2h'] for q in log))
    for f in [('C',),('C','J'),('profile',),('profile','C'),('profile','C','J')]:
        d=collections.defaultdict(collections.Counter)
        for x in log:d[tuple(x[k] for k in f)][x['return_2h']]+=1
        k='+'.join(f);summary[k+'_mixed']=sum(len(z)>1 for z in d.values());summary[k+'_minerr']=sum(min(z[0],z[1])for z in d.values())
        summary[k+'_multiple']=sum(sum(z.values())>1 for z in d.values())
    if log:table('holdout_%d.csv'%n,log)
    print(summary,flush=True)
    return summary
table('holdout_summary.csv',[run(n) for n in (9,10)])

"""Recover and check recurrences with the original exact verifier. Python >= 3.10."""
import sys,csv,json,zipfile,collections,os
from pathlib import Path
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'inputs'))
import induct as I
I.setlaw("G")
plan=json.loads((R/'plan.json').read_text())
root=Path(sys.argv[1])
if not __debug__: raise RuntimeError("Run Python with assertions enabled")
prior=json.loads(zipfile.ZipFile(R/'inputs/PairClock_906.zip').read('PairClock_906/data/certificates.json'))
known={(v['word'],v['sign']):v for v in prior}
def check(w,s,p,x,y,t,u,r):
    c=I.prove(x,y,r,p,s)
    assert c['duration0']==u-t
    return dict(word=w,sign=s,anchor=t,state=x,p=p,**c)
def predict(w,s):
    p,x=I.start(w,s); t=0
    if (w,s) in known:
        a=known[w,s]
        while t<a['anchor']:
            dt,x,_=I.tick(x,p,s);t+=dt
        assert t==a['anchor']
        y=x; u=t
        for _ in range(a['period_blocks']):
            dt,y,_=I.tick(y,p,s);u+=dt
        cert=check(w,s,p,x,y,t,u,a['period_blocks'])
        assert json.loads(json.dumps(cert))==a
        return dict(**cert,method='prior')
    # Only generate candidates on exact returns to a coarse class.
    # Collinear triples eliminate short false recurrences; proof always on all k.
    times=[]; states=[]; bykey=collections.defaultdict(list)
    for i in range(50000):
        n,v,c=x
        key=(c,tuple(sorted(range(len(v)),key=v.__getitem__)),tuple((a,b,(v[a]-v[b])%n) for a in range(p) for b in range(p,len(v)) if (v[a]-v[b])%n in (0,1,n-1)))
        for j in reversed(bykey[key][-64:]):
            y=states[j]
            if x==y:
                return dict(word=w,sign=s,p=p,anchor=times[j],state=y,bounded_period=t-times[j],kappa="0",steps=i,method='periodic')
            k=2*j-i
            if k<0 or n<=y[0] or states[k][2]!=c or states[k][0]+n!=2*y[0]:continue
            if any(a+b!=2*d for a,b,d in zip(v,states[k][1],y[1])):continue
            try:cert=check(w,s,p,y,x,times[j],t,i-j)
            except AssertionError:continue
            return dict(**cert,steps=i,method="short" if i<3000 else "extended")
        bykey[key].append(i)
        times.append(t);states.append(x)
        dt,x,_=I.tick(x,p,s);t+=dt
    return dict(word=w,sign=s,p=p,steps=50000,method='unresolved')
def run(key):
    w,s=key; c=predict(w,s)
    print(w,s,c.get('kappa'),c.get('steps'),c.get('method'),flush=True)
    (root/'cert'/f"{w}_{s}.json").write_text(json.dumps(c,separators=(',',':'))+'\n')
    return c
if __name__=='__main__':
    (root/'cert').mkdir(exist_ok=True,parents=True)
    words=list(dict.fromkeys([plan['primary'],'3000000300000000','2033','0103']+plan['secondary']+list(plan['deduced_control'])+[k[0] for k in known]))
    keys=[(w,s)for w in words for s in [1,-1]]
    with ProcessPoolExecutor(max_workers=4)as pool:results=list(pool.map(run,keys))
    with (root/'blocks.csv').open('w')as f:
        out=csv.writer(f);out.writerow('word sign method steps anchor L0 period S M h g b d kappa'.split())
        for c in results:
            a=c.get('counts',[]);h=c.get('passages_per_pair');g=c.get('delta_L');d=c.get('duration_slope')
            if a:assert sum(a[:2])-sum(a[2:])==g and g*h==d and F(g,h)==F(c['kappa'])
            out.writerow([c['word'],c['sign'],c['method'],c.get('steps'),c.get('anchor'),c.get('state',[None])[0],c.get('bounded_period'),sum(a[:2])if a else None,sum(a[2:])if a else None,h,g,c.get('duration0'),d,c.get('kappa')])

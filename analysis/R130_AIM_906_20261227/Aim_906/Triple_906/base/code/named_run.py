"""R130, independent named and mask engines, full states in both directions."""
import csv,gzip,io,sys
from pathlib import Path
import r130_reference as R
import core as m
assert __debug__
base=Path(sys.argv[1]); out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
eps=(1,-1)
def charges(w):
    return tuple(sum((x&b)==b for x in w) for b in (1,2,4,8,5,10))
def k(w):return '.'.join(str(a*8+b) for a,b in m.key(w))
def formed(z,y,d):
    v=m.inv(z) if d==1 else m.F(z)
    return int(all(y not in x+x[:3] for x in (m.fmt(v),m.fmt(m.stream(v,d)))))
starts=list(csv.DictReader((base/'data/unmarked.csv').open()))
assert len(starts)==len(set(r['ring'] for r in starts))==19798
bf=br=steps=0
with gzip.GzipFile(str(out/'named.csv.gz'),'wb',mtime=0) as f,io.TextIOWrapper(f,encoding='ascii',newline='')as tx:
    o=csv.writer(tx,lineterminator='\n')
    o.writerow('Z Bplus Bminus t mask K Kprev C5 C10'.split())
    for r in starts:
        s=r['ring'];z=m.read(s);q=charges(z)
        assert q[:4]==(3,)*4
        b=formed(z,r['Y'],1);c=formed(z,r['Y'],-1);bf+=b;br+=c
        assert b==int(r['formed'])
        for d,step,rev,ind in [(1,R.forward,R.backward,m.F),(-1,R.backward,R.forward,m.inv)]:
            x=R.named(z);w=z;last=k(z)
            for j in range(1,9):
                a=step(x,eps);w=ind(w)
                assert R.equal(rev(a,eps),x)
                assert R.cyclic(R.word(a))==w and charges(w)==q
                if j==3:assert m.fmt(w)==r['forward' if d>0 else 'backward']
                now=k(w);o.writerow([s,b,c,d*j,m.fmt(w),now,last,*q[4:]])
                steps+=1;x=a;last=now
print('starts',len(starts),'B+',bf,'B-',br,'named transitions',steps,'inverse tests',steps,'independent mask checks',steps)
assert (bf,br,steps)==(12630,11772,316768)

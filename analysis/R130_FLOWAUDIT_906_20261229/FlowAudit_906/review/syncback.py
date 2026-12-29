from discover import *
import dense
from induct import Aff
from fractions import Fraction
def groups():
    rows=list(csv.DictReader(gzip.open(root/'split_release/factorial/data/first.csv.gz','rt')))
    def get(name):return {r['word'] for r in rows if r['sign']=='-1' and r[name]=='0'}
    SG=get('S_G');XG=get('X_G');FY=get('F_Y')
    assert len(SG)==79 and SG==XG and len(FY)==286
    return sorted(SG),sorted(FY)
def triple(w):
    a=discover(w,-1,'G',4096)
    i,attempts,pre,t0,r,g,b,d,h,kind,value=a
    assert kind=='root'
    setlaw('G');p,z=start(w,-1);q=len(z[1])-p
    assert '3' not in w
    def walk(x):
        setlaw('G');u=tick(x,p,-1)
        for l in 'XS':
            setlaw(l);v=tick(x,p,-1);assert v==u
        return u
    for _ in range(pre):dt,z,counts=walk(z)
    z0=z
    for _ in range(r):dt,z,counts=walk(z)
    dx=[y-x for x,y in zip(z0[1],z[1])]
    def formal(y):return (Aff(y[0],g),tuple(Aff(x,m) for x,m in zip(y[1],dx)),y[2])
    z1=formal(z);z=formal(z0)
    for _ in range(r):dt,z,counts=walk(z)
    assert z==z1
    assert Fraction(value)==2*p*q
    return [w,'SXG',kind,value,t0,r,b]
def duo(w):
    i,attempts,pre,t0,r,g,b,d,h,kind,value=discover(w,-1,'Y',4096)
    assert kind=='linear',(w,kind)
    # Length increments of one tagged block then repeat every b dense ticks.
    z=x=dense.parse(w)
    for t in range(max(t0,38)+b+1):
        assert len(z)==len(x),(w,t)
        dense.law='F';_,z=dense.step(z,-1)
        dense.law='Y';_,x=dense.step(x,-1)
    return [w,'FY',kind,value,t0,r,b]
if __name__=='__main__':
    grp1,grp2=groups()
    with open(sys.argv[1],'w')as f:
        wr=csv.writer(f);wr.writerow('word laws mode value t0 steps b'.split())
        for seq,fn in [(grp1,triple),(grp2,duo)]:
            for w in seq:wr.writerow(fn(w));f.flush()

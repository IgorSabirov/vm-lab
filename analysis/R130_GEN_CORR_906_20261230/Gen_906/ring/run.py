from pathlib import Path
import csv, itertools, sys, time, json
from fractions import Fraction as F
from collections import Counter
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base/'source'))
import dense, induct as D, port
D.setlaw('G')
patterns=['906','7BC','46980']
def words(pattern):
    nums=[int(c,16) for c in pattern]
    M=sum(bool(x&5)+bool(x&10) for x in nums)
    for c in itertools.product((1,2,3),repeat=M):
        z=iter(c)
        a=[0,1,4,5]
        yield ''.join('%X'%((a[next(z)] if m&5 else 0)+(2*a[next(z)] if m&10 else 0)) for m in nums),''.join(map(str,c))
def identify(w,s,limit):
    r=D.find(w,s,limit)
    if 'bounded_period' in r:
        p,z=D.start(w,s);z0=z
        t=0; counts=[0]*4
        while t<r['bounded_period']:
            dt,z,v=D.tick(z,p,s); t+=dt
            counts=[x+y for x,y in zip(counts,v)]
        assert z==z0 and t==r['bounded_period']
        r.update(counts=counts)
    return r
def collect(limit=256,pre=None):
    t0=time.monotonic()
    for p in patterns:
        for w,c in words(p):
            for s in (1,-1):
                d=pre.get((w,s)) if pre else None
                if d is None or 'checked_blocks' in d:d=identify(w,s,limit)
                yield d
        print(p, time.monotonic()-t0,flush=True)
if __name__=='__main__':
    data=list(collect(int(sys.argv[1])))
    json.dump(data,open(sys.argv[2],'w'),separators=(',',':'))

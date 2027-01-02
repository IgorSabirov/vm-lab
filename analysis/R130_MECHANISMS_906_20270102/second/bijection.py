"""Empirical control of the two-step bijection. Does not count the ensemble."""
import sys
import random
from pathlib import Path
src=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]
sys.path.insert(0,str(src))
import core as c

def pair(b,w):
    u,v=c.transport([c.S(m) for m in b],w,-1)
    v=c.D(v,-1)
    return [c.S(m) for m in u[::-1]],c.D(v[::-1],-1)
def lengths(b,w,s,law):
    b,w=c.step(b,w,s,law)
    return len(b),len(c.step(b,w,s,law)[0])
rng=random.Random(906)
for n in (2,3,4,5,6,7,8,12,16,24,64):
    count=0; reject=0; commute=0; bad=0
    for _ in range(512):
        b=rng.choices(range(16),k=n)
        # Half of the tests deliberately favour vacancies, D and rare rewrites.
        w=rng.choices(range(16) if _%2 else [0,0,0,1,2,3],k=n)
        a,z=pair(b,w)
        count+=1
        bad+=int(lengths(b,w,-1,'S')!=lengths(a,z,1,'S'))
        reject+=int(lengths(b,w,-1,'G')!=lengths(a,z,1,'G'))
        y,v=c.rewrite(b,w,-1)
        commute+=int((y,c.D(v,-1))==c.rewrite(b,c.D(w,-1),-1))
    print(n,count,'S mismatch',bad,'D commutes',commute,'G mismatches (control)',reject)
    assert bad==0 and commute==count

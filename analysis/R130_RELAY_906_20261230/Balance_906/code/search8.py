# Post hoc existence search, fixed seed. No distributional use.
import random,sys
from pathlib import Path
from asym import I,measure,out
from verify import m
rng=random.Random(906)
for n in range(200):
 a=[1,2,3,0,0,0,0,0];b=a.copy();rng.shuffle(a);rng.shuffle(b)
 z=''.join(format(m(x,y),'X') for x,y in zip(a,b))
 rlist=[]
 for s in [1,-1]:
    r=I.find(z,s,limit=1200)
    if 'durations' not in r:break
    measure(z,s,r['state'],r['p'],r['durations'],True,r['kappa'])
    if out[-1][-2]:break
    rlist.append((z,s,r['anchor'],r['period_blocks'],r['kappa'],*[str(x) for x in out[-1][13:16]]))
 if len(rlist)==2:
    print(n,rlist,flush=True)
    if out[-2][15]*out[-1][15]<0:break

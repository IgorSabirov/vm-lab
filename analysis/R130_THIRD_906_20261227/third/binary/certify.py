"""Enumeration of reversible radius <=2 rules fixing zero, plus exact cone certificates."""
from pathlib import Path
import sys, csv
from itertools import product
from collections import Counter
from allrules import candidates
from binary import run,inj,rules
from exact import power
out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
def pair(f):
    for n in range(11,19):
        seen={}
        for w in product((0,1),repeat=n):
            a=run(w,f,2)
            if a in seen:return list(map(lambda x:''.join(map(str,x)),(w,seen[a],a)))
            seen[a]=w
    raise AssertionError("increase bound")
if not __debug__:raise RuntimeError('no -O')
cs=sorted(candidates(5))
assert len(cs)==len(set(cs))==33
conserving=set(rules(2))
assert len(conserving)==428
ok=[];bad=[]
for u in cs:
    f=tuple(u>>i&1 for i in range(32))
    if not inj(f,2):
        bad.append((format(u,'08x'),*pair(f)))
        print('rejected',bad[-1],flush=True)
        continue
    # Find the speed from an isolated site. The actual proof checks all cones.
    z=(0,)*14+(1,)+(0,)*14
    for n in (1,2,3):
        z=run(z,f,2)
        if sum(z)==1:break
    assert sum(z)==1 and (z.index(1)-14)%n==0
    v=(z.index(1)-14)//n
    for k in (1,2,3,6):
        mismatch=power(f,k,v)
        if mismatch==0: break
    assert not mismatch
    ok.append((format(u,'08x'),v,k,4*k+1,1<<(4*k+1),mismatch,int(f in conserving)))
assert len(ok)==31 and len(bad)==2
assert set(f for f in conserving if inj(f,2))==set(tuple((x>>i)&1 for x in range(32)) for i in range(5))
for name,h,rows in [('accepted','hex,velocity,power,width,words,differences,conserves_count',ok),('rejected','hex,left,right,same_output',bad)]:
    with (out/(name+'.csv')).open('w',newline='')as fh:
        wr=csv.writer(fh,lineterminator='\n')
        wr.writerow(h.split(','));wr.writerows(rows)
print('least certified powers',Counter(w[2] for w in ok))
print('PASS')

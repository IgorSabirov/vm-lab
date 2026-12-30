"""Cross-check effective trigger on the pre-I cut for both time branches.
No re-labelling of a carrier when it moves, splits or merges."""
import dense,itertools,sys,csv
from pathlib import Path
from collections import Counter
dense.law='G'
def read(z,s):
    bits={};e=set()
    for i,(m,a,b) in enumerate(z):
        if a is not None:bits[0,a]=int(bool(m&4))
        if b is not None:bits[1,b]=int(bool(m&8))
        if a is not None and b is not None and m!=(12 if s==1 else 3):e.update([(0,a),(1,b)])
        v,j,k=z[(i+1)%len(z)]
        if s==1 and (m,v)==(8,4):e.update([(0,j),(1,b)])
        if s==-1 and (m,v)==(1,2):e.update([(0,a),(1,k)])
    assert e<=bits.keys()
    return bits,e
def check(s):
    counts=Counter();starts=0
    for n in (1,2,3):
     for t in itertools.product('0123456789ABCDEF',repeat=n):
        z=dense.parse(''.join(t))
        if not all(any(x[i] is not None for x in z) for i in (1,2)):continue
        starts+=1;w=[]
        for j in range(26):
            y,z=dense.step(z,s)
            w.append(read(y,s))
        if s<0:w.reverse()
        for (a,_),(b,_),(c,e) in zip(w,w[1:],w[2:]):
            assert a.keys()==b.keys()==c.keys()
            for k in b:
                assert a[k]^c[k]==(b[k] if k in e else 0)
                counts[b[k],int(k in e)]+=1
    assert len(counts)==4 and starts==4203
    return (s,starts,sum(counts.values()),*(counts[i,j]for i in range(2)for j in range(2)))
rows=[check(s) for s in (1,-1)]
with open(Path(sys.argv[1])/'recurrence.csv','w')as f:
    tab=csv.writer(f,lineterminator='\n');tab.writerow('sign seeds triples x0e0 x0e1 x1e0 x1e1'.split());tab.writerows(rows)
print(rows)

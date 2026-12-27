"""Positive witness at the same circumference. No claim about minimality."""
from pathlib import Path
from collections import Counter
import audit as a
import csv,sys
if not __debug__:raise RuntimeError('no -O')
a.r=a.load(a.HERE.parent/'inputs'/'r130_reference.py')
rows=[['seed','t','mask','N','split3','merge12','splitC','merge84']]
p=[]
for seed,expected in [('1122448','96601'),('1212484','90661')]:
    x=a.named(seed)
    tr=[x]
    for t in range(5):
        w=a.canon(x)
        rows.append((seed,t,w,len(w),*a.counts(w)))
        print(t,w,a.counts(w))
        if t==2:
            assert w==a.rot(expected) and not any(a.counts(w))
            p.append(expected)
        if t==3:
            assert a.counts(w)[2:]==((1,0) if seed=='1122448' else (0,1))
        x=a.full(x,1,a.X);tr.append(x)
    for v in tr[-2::-1]:
        x=a.full(x,-1,a.X)
        assert a.r.equal(x,v)
assert Counter(p[0])==Counter(p[1]) and all(w.replace('0','')=='9661' for w in p)
with open(sys.argv[1],'w',newline='') as f:csv.writer(f,lineterminator='\n').writerows(rows)

"""Single action in both time directions at the same gap. Reference via named vertices."""
import csv,sys
from collections import Counter
import audit as a
if not __debug__:raise RuntimeError("run without -O")
a.r=a.load(a.HERE.parent/'inputs'/'r130_reference.py')
rows=[['seed','t','mask','N','I_forward_input','split3','merge12','splitC','merge84','I_backward_input','reverse_split3','reverse_merge12','reverse_splitC','reverse_merge84','next_N','prior_N']]
seeds=['11224448','12124484']
assert Counter(seeds[0])==Counter(seeds[1])
states=[]
for b,seed in enumerate(seeds):
    x=a.named(seed);tr={0:x};sign=1-2*b
    for s in (-1,1):
        for j in range(5):tr[s*(j+1)]=a.full(tr[s*j],s,a.X)
    for t in range(-4,5):
        x=tr[t]
        p=a.full(x,-1,a.X)
        q=a.full(x,1,a.X)
        assert a.r.equal(tr[t+1],q) and a.r.equal(tr[t-1],p)
        assert a.r.equal(a.full(a.T(x),-1,a.X),a.T(q))
        v=a.canon(x)
        u=a.canon(a.r.transport(x,2,True))
        rows.append([seed,t,v,len(x),v,*a.counts(v),u,*a.counts(u),len(q),len(p)])
        if t==2:
            z=v[v.index('9'):]+v[:v.index('9')]
            assert z==('966401','906641')[b]
            states.append(z)
            assert not any(a.counts(v)) and len(q)==6 and len(p)==6+sign
            assert a.counts(u)==((1,0,0,0),(0,1,0,0))[b]
        if t==3:
            assert a.counts(v)==((0,0,1,0),(0,0,0,1))[b]
            assert len(q)==6+sign
assert Counter(states[0])==Counter(states[1]) and all(v.replace('0','')=='96641' for v in states)
with open(sys.argv[1],'w',newline='') as f:csv.writer(f,lineterminator='\n').writerows(rows)
print('Equal six-site rings. One action in each direction. PASS')

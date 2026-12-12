"""Optimize directly over all compositions into alternating runs, without the formula for C_i."""
import itertools,json,sys,csv
from collections import Counter
from pathlib import Path
from law import minimum
out=Path(sys.argv[1])/'orders'
out.mkdir()
def comp(n,r):
    for cuts in itertools.combinations(range(1,n),r-1):
        yield tuple(b-a for a,b in zip((0,)+cuts,cuts+(n,)))
ct=Counter()
with (out/'order_minima.csv').open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['p','q','r','orders','p_groups','q_groups','observed','predicted','error'])
    for p,q in itertools.product(range(1,10),repeat=2):
        low=10**9
        for r in range(1,min(p,q)+1):
            best=10**9
            cases=0
            for a,b in itertools.product(comp(p,r),comp(q,r)):
                cases+=1
                # Each b-a junction is packed into one site. At a cut,
                # a lone-lone adjacent 12 would cause a merger, so rule it out.
                need=p+q-r
                for i in range(r):
                    order=[(i+j)%r for j in range(1,r+1)]
                    seq=''.join('b'*b[j]+'a'*a[j] for j in order)[1:-1]
                    pairs=sum(seq[:k].count('b') for k,x in enumerate(seq) if x=='a')
                    need+=max(pairs,int(a[i]>1 and b[(i+1)%r]>1))
                if need<best:
                    best=need
                    ans=(a,b)
            expected=p*q+(r-1)*(r-2)//2*(p+q)-(r-1)*r*r//2
            w.writerow([p,q,r,cases,*ans,best,expected,best-expected])
            assert best==expected
            ct['orders']+=cases
            ct['fixed_r']+=1
            low=min(low,best)
        assert low==minimum(p,q)
        ct['populations']+=1
print(json.dumps(ct))
(out/'summary.json').write_text(json.dumps(ct,indent=2)+'\n')

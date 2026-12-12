"""History-only tests, no use of the calendar in generating scalar event times."""
from collections import Counter
import csv,json,itertools,math,sys
from pathlib import Path
out=Path(sys.argv[1])/'history'
out.mkdir()
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'inputs/author'))
import verify
def direct(w,count):
    # Per-species sorted site coordinates, no pair identifiers.
    a=[i for i,x in enumerate(w) if x&1]
    b=[i for i,x in enumerate(w) if x&2]
    t=0
    L=len(w)
    times=[]
    while len(times)<count:
        meet=sorted(set(a)&set(b))
        times.extend([t]*len(meet))
        L+=len(meet)
        a=[(i+sum(j<i for j in meet)-1)%L for i in a]
        b=[i+sum(j<=i for j in meet) for i in b]
        t+=1
    return times
def control(h,late):
    # At -h, the gap between final b and first a has h+late zeros.
    q=h+3
    L=2*q+1
    w='2'*q+'0'*(h+late)+'11'+'0'*(2-late)
    state=verify.labelled(tuple(map(int,w)))
    hist=[]
    for s in range(h+L):
        if s==h:
            now=''.join(str(int(a is not None)+2*int(b is not None)) for a,b in state)
            assert now=='2'*q+'0'*late+'11'+'0'*(h+2-late)
        hist.append(len(state))
        state,m=verify.step(state)
        assert m==0
    return now,hist[:h+1],len(state)-L
stats=Counter()
with (out/'ambiguity.csv').open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['past_steps','L','late_word','early_word','gain_late','gain_early'])
    for h in range(65):
        no,hn,gn=control(h,1)
        yes,hy,gy=control(h,0)
        assert hn==hy==[2*h+7]*(h+1) and (gn,gy)==(2*h+5,2*h+6)
        w.writerow([h,2*h+7,no,yes,gn,gy])
        stats['equal_histories_different_gains']+=1
with (out/'tail.csv').open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['word','p','q','P','first_n_tested','tested','max_abs_error','coprime_tested','last_t'])
    for L in range(1,6):
        for seq in itertools.product(range(4),repeat=L):
            p=sum(x&1 for x in seq)
            q=sum(x>>1 for x in seq)
            P=p*q
            if P==0 or any(x==1 and seq[(i+1)%L]==2 for i,x in enumerate(seq)):continue
            if any(seq[i:]+seq[:i]<seq for i in range(1,L)):continue
            stats['classes']+=1
            first=2*P*(L+P)
            events=direct(seq,first+6*P)
            cp=math.gcd(p,q)==1
            for n in range(first,first+4*P):
                assert events[n+2*P]-2*events[n+P]+events[n]==P
                stats['aggregate']+=1
                if cp:
                    assert events[n+P]-events[n]==L+n+(p-1)*(q-1)//2
                    stats['coprime']+=1
            w.writerow([''.join(map(str,seq)),p,q,P,first,4*P,0,4*P if cp else 0,events[-1]])
seq=tuple(map(int,'222000110'))
ev=direct(seq,40)
control_triple=[ev[k] for k in (23,29,35)]
assert control_triple==[75,109,148]
stats['early_control_triple']=control_triple
print(json.dumps(stats))
(out/'summary.json').write_text(json.dumps(stats,indent=2)+'\n')

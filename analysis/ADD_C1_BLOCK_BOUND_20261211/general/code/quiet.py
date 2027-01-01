from pathlib import Path
from collections import Counter
import json,sys,csv
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'inputs/author'))
import verify
out=Path(sys.argv[1])/'quiet'
out.mkdir()
def direct(word,h,allow_fail):
    w=tuple(map(int,word))
    state=verify.labelled(w)
    L=len(state)
    for t in range(h):
        state,m=verify.step(state)
        assert not m
        if len(state)!=L:
            if allow_fail:return None
            raise AssertionError((word,t))
    now=''.join(str(int(a is not None)+2*int(b is not None)) for a,b in state)
    for t in range(L):
        state,m=verify.step(state)
        assert not m
    return now,len(state)-L
stats=Counter()
with (out/'guarantee.csv').open('w',newline='') as f, (Path(sys.argv[1])/'checks/classes.csv').open() as g:
    rows=csv.writer(f)
    rows.writerow(['word','p','q','quiet_needed','state_after_quiet','gain','pq'])
    for r in csv.DictReader(g):
        p,q=int(r['p']),int(r['q'])
        stats['screened']+=1
        h=max(0,(p-1)*(q-1)-1)
        z=direct(r['word'],h,True)
        if z is None:continue
        now,gain=z
        assert gain==p*q
        rows.writerow([r['word'],p,q,h,now,gain,p*q])
        stats['qualifying']+=1
        stats['nontrivial_h']+=int(h>0)
with (out/'sharpness.csv').open('w',newline='') as f:
    rows=csv.writer(f)
    rows.writerow(['p','q','L','shared_quiet_steps','late_word','early_word','gain_late','gain_early','one_more_quiet_word','gain_one_more'])
    for p in range(2,13):
        for q in range(2,13):
            C=(p-1)*(q-1)
            if C<2:continue
            def prepare(zeros):
                return '2'*q+'0'*zeros+'1'*p+'0'*(C-zeros)
            late,g1=direct(prepare(C-1),C-2,False)
            early,g2=direct(prepare(C-2),C-2,False)
            nxt,g3=direct(prepare(C-1),C-1,False)
            assert late==prepare(1) and early==nxt==prepare(0)
            assert (g1,g2,g3)==(p*q-1,p*q,p*q)
            rows.writerow([p,q,len(late),C-2,late,early,g1,g2,nxt,g3])
            stats['sharpness_pairs']+=1
print(json.dumps(stats))
(out/'summary.json').write_text(json.dumps(stats,indent=2)+'\n')

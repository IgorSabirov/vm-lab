"""One A, one B. Certificate of non-periodicity: hit a backward escaping coordinate."""
import sys, csv, itertools
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parent/'engine'))
import internal as u
r=u.r
if not __debug__: raise RuntimeError
def high(z):
    return len(z)%2==0 and all(q in (0,4,8) for _,q in z) and sum(i for i,(_,q) in enumerate(z) if q)%2==1
def trial(w,l,h):
    x=r.initial(w)
    q=[{x:r.ONE},{x:r.ONE}]
    ray=high(x) or (all(m in (0,1,2) for _,m in x) and high(next(iter(u.step(q[0],l,True,True,False,1)))))
    for j in range(h+1):
        for rev in (1,0):
            if j:
                if len(q[rev])>10000: return 'open',j-1,'','','',''
                q[rev]=u.step(q[rev],l,True,rev,False,1)
            state=q[rev]
            assert sum(map(r.abs2,state.values()))==16**j
            if j and x in state and len(state)==1:
                assert not ray
                a,b=state[x]
                return 'period',j,w,F(a,4**j),F(b,4**j),1
            for y,(a,b) in state.items():
                if high(y):
                    return ('ray' if ray else 'escape'),(-j if rev else j),u.word(y),F(a,4**j),F(b,4**j),F(a*a+b*b,16**j)
    return 'open',h,'','','',''
def run(out,nmax,h):
    out.mkdir(exist_ok=True,parents=True)
    with (out/'one.csv').open('w') as f,(out/'totals.csv').open('w') as g:
        d=csv.writer(f,lineterminator='\n');c=csv.writer(g,lineterminator='\n')
        d.writerow(['law','n','word','class','step_or_period','target_masks','Re','Im','probability'])
        c.writerow(['law','n','total','ray','period','escape','open','max_abs_step'])
        for n in range(1,nmax+1):
            for law in ('joint','plus','minus'):
                cnt=Counter(); t=0
                for i,a,b in itertools.product(range(n),range(1,4),range(1,4)):
                    w=[0]*n;w[0]=r.mask(a,0);w[i]+=r.mask(0,b)
                    w=''.join('%X'%m for m in w)
                    y=trial(w,law,h);d.writerow([law,n,w,*y])
                    cnt[y[0]]+=1;t=max(t,abs(y[1]))
                assert sum(cnt.values())==9*n
                row=[law,n,9*n,*(cnt[k] for k in ['ray','period','escape','open']),t]
                c.writerow(row);print(*row,flush=True);g.flush();f.flush()
if __name__=='__main__':run(Path(sys.argv[1]),*map(int,sys.argv[2:]))


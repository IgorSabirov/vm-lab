"""Cross-check aggregate identities and nine controls using the established I,Q."""
from itertools import product,permutations
from pathlib import Path
import sys,csv
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'source'))
import dense as d
d.law='G'
from collections import Counter
P=[''.join(v) for v in permutations('123')]
def key(r):return tuple(r[s] for s in ('free_A','free_B','hit_A','hit_B'))
rows=list(csv.DictReader((here/'control.csv').open()))
assert len(rows)==2592
assert {(key(r),int(r['t'])) for r in rows}==set(product(product(P,repeat=4),(-23,23)))
for r in rows:
    a,b,c,e=key(r);t=int(r['t'])
    free=(a,b)==(c,e)
    expected=(free if t==-23 else free and a not in ('231','312') and b not in ('231','312'))
    if t==-23:expected|=key(r)==('213','213','231','231')
    assert (int(r['own_inputs'])==49)==expected
    assert sum(int(r['own_'+j]) for j in ('A1','A4','B1','B4'))==int(r['own_colours'])
def caps(z):
    a={a:(m&1)+2*bool(m&4) for m,a,b in z if a is not None}
    b={b:bool(m&2)+2*bool(m&8) for m,a,b in z if b is not None}
    return (a[1],a[4],b[1],b[4])
def ltable(h):
    sa,sb,ca,cb=h
    full={}
    for m in range(16):
        a=(m&1)+2*bool(m&4);b=bool(m&2)+2*bool(m&8)
        x=int((ca if b else sa)[a-1]) if a else 0
        y=int((cb if a else sb)[b-1]) if b else 0
        full[m]=(0,1,4,5)[x]+(0,2,8,10)[y]
    return {1:full,-1:{v:k for k,v in full.items()}}
def evolve(z,h,s):
    if s==1:z=d.Q(d.I(z),1)
    z=[(h[m],a,b) for m,a,b in z]
    return z if s==1 else d.I(d.Q(z,-1))
out=[]
for r in rows:
    sa,sb,ca,cb=key(r)
    if not ((sa==sb=='213' and ca==cb) or (sa in ('213','231') and sb in ('213','231') and ca==cb=='231')):continue
    s=int(r['t'])//23;h=ltable(key(r))[s]
    passed=0;counts=0
    for i,j in product('679BDEF',repeat=2):
        x=d.parse('09'+i+'609'+j+'6')
        v=caps(x)
        pred=tuple(int((ca if k<2 else cb)[u-1]) for k,u in enumerate(v))
        for _ in range(23):
            y=evolve(x,h,s)
            if key(r)==('213','213','231','231'):assert y==d.step(x,s)[1]
            x=y
        obs=caps(x);passed+=pred==obs;counts+=sum(u==v for u,v in zip(obs,pred))
        out.append(['.'.join(key(r)),r['t'],i+j]+[''.join(map(str,w)) for w in (v,pred,obs)])
    assert passed==int(r['own_inputs']) and counts==int(r['own_colours'])
assert len(out)==9*2*49
with (here/'examples.csv').open('w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['law','time','centers','initial','expected','observed'])
    w.writerows(out)
print('OK, 1296 laws, 2 directions, 9 laws independently checked')

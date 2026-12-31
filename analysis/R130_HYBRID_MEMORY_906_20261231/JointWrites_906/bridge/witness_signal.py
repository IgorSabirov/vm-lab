"""Usage: python witness_signal.py path/to/synch/witness_pair.csv
Uses only the adjacent named-state implementation tagged.py and Python 3.
Read-only projections on the inverse G3 witnesses, no crystal or BBN integration.
"""
from pathlib import Path
import sys,csv
from collections import Counter
from functools import lru_cache
f=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(f.parent))
from tagged import start,show,patch,Q,I,L
def active(z):
    return {a for (a,c),(b,h) in z if c and h and c!=h}
@lru_cache(maxsize=65536)
def step(z):
    v,ops,e=I(Q(z,-1),-1)
    return L(v,-1),ops,e,active(v) # before next L^-1, as in crystal.active
@lru_cache(maxsize=256)
def history(word):
    v=start(word)
    xs=[v]
    for _ in range(142):xs.append(I(Q(L(xs[-1],-1),-1),-1)[0])
    return xs
def reset(z):
    j=next(i for i,(a,b) in enumerate(z) if a[0]=='A1')
    return z[j:]+z[:j]
def run(r):
    assert r['dir']=='-1' and r['first_E']=='-1'
    k,l,R,first=map(int,(r['k'],r['l'],r['return_step'],r['first_I']))
    p,q=map(patch,r['tweaks'].split())
    y=L(history(r['start'])[k],-1,p)
    for h in range(k+1,l+1):
        y=L(I(Q(y,-1),-1)[0],-1,q if h==l else None)
    x=L(history(r['start'])[l],-1)
    assert (show(x),show(y))==(r['postL'],r['alt'])
    origin=reset(x),reset(y)
    diffs={};touched=set();g=[];counts=[];E=[]
    for h in range(R):
        x,a,m,u=step(x)
        y,b,n,v=step(y)
        assert m==n
        E.append(m)
        g.append(len(y)-len(x))
        counts.append(len(v)-len(u))
        touched.update(u^v)
        for key,d,t in [('I',a!=b,h),('S-M',g[-1],h),('sumW',counts[-1],h+1),
                        ('anyW',u!=v,h+1),('W_firstA','A1' in (u^v),h+1)]:
            if d:diffs.setdefault(key,t)
    assert first==diffs['I'] and g[-1]==0
    assert len(x)==len(origin[0]) and show(origin[0]) in show(x)*2
    assert len(y)==len(origin[1]) and show(origin[1]) in show(y)*2
    # Check that all A tags return at the same rotation as colours.
    # B labels may still be permuted. Only the A label enters active().
    def A_profile(z):
        return [(a,c,h) for (a,c),(b,h) in reset(z)]
    assert [A_profile(x),A_profile(y)]==[A_profile(z) for z in origin]
    # First nonzero difference in length is also first nonzero difference in S-M.
    key=(l-k,first,*(diffs.get(k,-1) for k in ['S-M','sumW','anyW','W_firstA']),
         len(touched),int((reset(x),reset(y))==origin),max(map(abs,g)),sum(counts))
    assert key[1]==key[2]==key[3]-1==key[4]-1 and key[6]==2 and key[8:]==(1,0)
    return key,(g,counts,E)
with f.open() as stream:
    hist=Counter()
    for i,r in enumerate(csv.DictReader(stream)):
        key,s=run(r)
        if i==0:print('Example',r,*s,sep='\n',file=sys.stderr)
        hist[key]+=1
w=csv.writer(sys.stdout,lineterminator='\n')
w.writerow('gap first_I first_S_minus_M first_sumW first_anyW first_W_default n_changed_A tags_return max_abs_dL sum_dW cases'.split())
for key,n in sorted(hist.items()):w.writerow((*key,n))

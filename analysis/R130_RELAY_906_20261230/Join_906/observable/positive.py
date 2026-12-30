"""Independent all-input test for the survivor. Exact profile keys, Python standard library."""
from verify import *
from math import gcd
from itertools import combinations
def obs(w):
    n,p,a=profile(w)
    return (n,tuple((i//g,p//g)for i in a for g in [gcd(i,p)]))
def bucket(words):
    g={}
    for w in words:g.setdefault(obs(w),[]).append(w)
    return [v for v in g.values() if len(v)>1]
def scan(words,L,sign):
    depth=1
    law=dict(zip(map(decode,range(16)),parse(L)))
    assert all(law[b,a]==(v,u)for (a,b),(u,v)in law.items())
    if sign<0:law={b:a for a,b in law.items()}
    groups=bucket(words)
    while groups:
        depth+=1
        assert depth<=20
        groups=[u for v in groups for u in bucket(tick(w,law,sign)for w in v)]
    return depth
def seeds(n):
    masks=[(1<<i)+(1<<j)for i,j in combinations(range(n),2)]
    base=2**n-1
    leads=[a for a in masks if all(a<=((a>>k)|((a<<(n-k))&base))for k in range(1,n))]
    words=set()
    for a,b,c,d in product(leads,masks,masks,masks):
        w=tuple(((a>>i&1)+2*(c>>i&1),(b>>i&1)+2*(d>>i&1))for i in range(n))
        words.add(orbit(w))
    return words
if __name__=='__main__':
    assert __debug__
    root=Path(sys.argv[1])
    target=set(support())-{x['law']for x in csv.DictReader((root/'cycles.csv').open())}
    assert len(target)==1
    rule,=target
    with (root/'positive.csv').open('w')as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow('law N folded from_past from_future'.split())
        for n in range(3,9):
            words=seeds(n)
            depths=[scan(words,rule,sg)for sg in [-1,+1]]
            expected=[int(r['mask'])for r in csv.DictReader((root/'windows.csv').open())if r['n']==str(n)and r['weights']=='2222'and r['law']==rule]
            assert expected==depths
            out.writerow([rule,n,len(words),*depths])
            print(rule,n,len(words),depths,flush=True)

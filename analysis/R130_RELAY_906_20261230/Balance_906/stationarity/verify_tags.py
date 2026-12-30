"""Track both persistent labels across a split, a delayed meeting and the two merges."""
from families import *
import tagged as d
d.law='G'
def check(g,s):
    w=d.parse(show(a(g)))
    expected=[{(0,0),(1,1),(2,2)},{(1,0),(2,1),(0,2)},{(2,0),(0,1),(1,2)}]
    records=[];counter=Counter()
    for j in range(3*g):
        y,w=d.step(w,s)
        t=(j if s==1 else -j-1)%(3*g)
        e=set()
        for i,(m,x,bid)in enumerate(y):
            m2,u,v=y[(i+1)%len(y)]
            if x!=None and bid!=None and m!=(12 if s>0 else 3):e.add((x,bid))
            if s>0 and (m,m2)==(8,4):e.add((u,bid))
            if s<0 and (m,m2)==(1,2):e.add((x,v))
        assert e==(expected[t//g] if t%g==0 else set()),(s,t,e)
        if e:records.append((t,sorted(e)))
        counter.update(e)
    assert len(counter)==9 and set(counter.values())=={1}
    initial=d.parse(show(a(g)))
    assert any(w==initial[i:]+initial[:i]for i in range(len(w)))
    return records
if __name__=='__main__':
    assert __debug__
    for i in range(3,66,2):
        for sign in (1,-1):
            k=check(i,sign)
            if i==3:print(i,sign,k)
    print('9 labelled pairs, 32 odd spacings, both signs')

"""Independent forward search. No F in any initial word. No anchors or post-contact input used to compute a step."""
from itertools import combinations,product
from pathlib import Path
import csv,math
BASE=Path(__file__).resolve().parent
out=BASE/'runs/data'
def rot(v):return min(v[j:]+v[:j]for j in range(len(v)))
def c(code):
    return int(bool(code&1))+2*bool(code&4)
def b(code):
    return c(code>>1)
def collision(j,k):
    if j and k:f=(0,2,3,1)
    else:f=(0,2,1,3)
    return (0,1,4,5)[f[j]]+(0,2,8,10)[f[k]]
def step(x):
    y=[]
    for i,a in enumerate(x):
        d=x[(i+1)%len(x)]
        if a==3:y.extend([1,2])
        elif a==12:y.extend([8,4])
        elif a==1 and d==2:y.append(3)
        elif a==8 and d==4:y.append(12)
        elif (x[i-1],a) not in ((1,2),(8,4)):y.append(a)
    return tuple(collision(c(y[(i+1)%len(y)]),b(v))for i,v in enumerate(y))
def words(n):
    for a in combinations(range(n),3):
        for t in product((1,4,5),repeat=3):
            w=[0]*n
            for i,v in zip(a,t):w[i]=v
            yield tuple(w)
def hx(w):return ''.join('%X'%v for v in w)
if __name__=='__main__':
    if not __debug__:raise RuntimeError()
    cases={};counts=[]
    for n in range(3,7):
        inp=list(words(n));num=seen=hit=context=0
        assert len(inp)==math.comb(n,3)*27
        for x,y in product(inp,repeat=2):
            q=tuple(i+2*j for i,j in zip(x,y))
            num+=1
            if 15 in q:continue
            seen+=1
            r=step(q)
            if 15 not in r:continue
            hit+=1
            if len(r)!=4 or r.count(0)!=1:continue
            h=rot(r)
            if h[2]!=15:continue
            context+=1
            a,b0=hx(h),hx(rot(q))
            if a not in cases:cases[a]=b0
            assert cases[a]==b0
        counts.append([n,num,seen,hit,context,context//n])
    print(counts)
    assert len(cases)==81
    with open(out/'forward_search.csv','w')as f:
        wr=csv.writer(f,lineterminator='\n');wr.writerow('length all no_F any_F target_labeled target_cyclic'.split());wr.writerows(counts)
    with open(out/'forward_witnesses.csv','w')as f:
        wr=csv.writer(f,lineterminator='\n');wr.writerow(['initial','word'])
        for a in sorted(cases):wr.writerow([cases[a],a])
    prior=list(csv.DictReader(open(out/'precursors.csv')))
    assert cases=={r['word']:rot(r['previous'])for r in prior}

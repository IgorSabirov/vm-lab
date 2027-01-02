"""Recount via a uniform slice just before each first rewrite. D preserves
the vacant set and permutes lower words. Upper/lower ports carry 0..3;
the lower port is compressed to 0 vs nonzero with multiplicity 1 or 3.
Only the passage between the two rewrites can affect either increment."""
from itertools import product
from collections import Counter
import math
states=list(product(range(4),range(4),range(2),range(2)))
weight={s:3**sum(s[2:]) for s in states}
X=(1,0,0,0);Y=(0,1,0,0);U=(0,2,0,0);V=(2,0,0,0)
split={(1,1,0,0):(X,Y),(2,2,0,0):(U,V)}
merge={v:k for k,v in split.items()}
def gate(x):
    y=[]
    for i,s in enumerate(x):
        pair=s,x[(i+1)%len(x)]
        if s in split: y.extend(split[s])
        elif pair in merge: y.append(merge[pair])
        elif (x[i-1],s) not in merge: y.append(s)
    return y
S=[0,2,1,3]; Gp=[0,2,3,1]; Gm=[0,3,1,2]
def colour(x,g):
    r=[]
    for a,b,w,q in x:
        lut=g if a*b else S
        r.append((lut[a],lut[b],w,q))
    return r
def shift(x,d):
    return [(x[(i+d)%len(x)][0],b,x[(i+d)%len(x)][2],q) for i,(_,b,_,q) in enumerate(x)]
def measure(x):
    return sum(int(s in split)-int((x[i-1],s) in merge) for i,s in enumerate(x))
def count(n):
    cnt={name:Counter() for name in ['+S','-S','+G','-G']}
    for x in product(states,repeat=n):
        w=math.prod(weight[s] for s in x)
        y=gate(x)
        dx=len(y)-n
        for name,z in zip(cnt,[colour(shift(y,1),S),shift(colour(y,S),-1),colour(shift(y,1),Gp),shift(colour(y,Gm),-1)]):
            cnt[name][dx,measure(z)]+=w
    assert cnt['+S']==cnt['-S']
    for name,c in cnt.items():
        total=sum(c.values())
        assert total==256**n
        m=sum(d1*w for (d1,d2),w in c.items())
        assert m*32768==n*255*total
        m2=sum(d2*w for (d1,d2),w in c.items())
        h=[sum(d2*w for (d1,d2),w in c.items() if ((d1>0)-(d1<0))==k) for k in [1,-1,0]]
        print(n,name,total,m,m2,h,dict(sorted(c.items())),flush=True)
if __name__=='__main__':
    count(2)
    count(3)

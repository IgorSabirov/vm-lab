"""Cross-check the third-step effect with the exact source of rings.py."""
from hashlib import sha256
from pathlib import Path
from itertools import product
from collections import Counter
import json
import sys
import importlib.util
if not __debug__:
    raise RuntimeError("Enable assertions")
if len(sys.argv)!=2:
    raise SystemExit("python3 -B control.py /path/to/rings.py")
path=Path(sys.argv[1])
assert sha256(path.read_bytes()).hexdigest()=="a78581f32d9cdb9bd1e36466f0a4c42aedf2008cf3103609f156369be00fda67"
spec=importlib.util.spec_from_file_location('rings',path)
R=importlib.util.module_from_spec(spec)
spec.loader.exec_module(R)

def k(x):return int(x&3==3)
def H(w):return sum((x & (x>>2) & 3).bit_count() for x in w)
def amounts(w):return R.charge(w)+(H(w),)
def formula(l,r,X,Y,alpha,beta):
    return l*k(Y)+r*k(X)+l*r*((X>>1&1)*(1-alpha)+(Y&1)*(1-beta))

def proof_table():
    pure=(0,1,2,4,5,8,10)
    outcomes=Counter()
    for L,S,B,A,alpha,beta in product(pure,pure,(0,2,8,10),(0,1,4,5),(0,1),(0,1)):
        X=B|(L&5)
        Y=(S&10)|A
        left,right=L&10,S&5
        a=(3*alpha,X,left|right,Y,3*beta)
        b=(3*alpha,X,left,right,Y,3*beta)
        assert R.charge(a)[2]==R.charge(b)[2]
        predicted=formula(left>>1&1,right&1,X,Y,alpha,beta)
        loss=R.charge(R.D(a,1))[2]-R.charge(R.D(b,1))[2]
        assert loss==predicted and 0<=loss<=2
        outcomes[loss]+=1
    assert sum(outcomes.values())==3136
    return dict(sorted(outcomes.items()))

def loss(i,j,x,y):
    return i*j*((x>>1&1)*(1-k(y))+(y&1)*(1-k(x)))

def reduced():
    outcomes=Counter()
    for b,a,x,y,f,h in product((0,2,8,10),(0,1,4,5),range(16),range(16),(0,1),(0,1)):
        i,j=b>>1&1,a&1
        L=R.dr.get(b,b) if k(x) else b
        S=R.dl.get(a,a) if k(y) else a
        X=(x&10)|(L&5)
        Y=(S&10)|(y&5)
        alpha=f*(x&1)
        beta=h*(y>>1&1)
        target=loss(i,j,x,y)
        assert formula(L>>1&1,S&1,X,Y,alpha,beta)==target
        outcomes[target]+=1
    assert dict(outcomes)=={0:53*256,1:10*256,2:256}
    return dict(sorted(outcomes.items()))

def third(z):
    p=R.D(R.Q(z),1)
    g=R.Q(p)
    cat_left,cat_right=k(g[-3]),k(g[1])
    effect=formula(p[-1]>>1&1,p[0]&1,g[-2],g[0],cat_left,cat_right)
    v=R.Q(z)
    assert effect==loss(v[-1]>>1&1,v[0]&1,p[-2],p[1])
    return R.charge(R.D(g,1))[2],effect

def all_z():
    results={}
    for n in (3,4,5):
        histogram=Counter()
        for row in product(range(16),repeat=n-1):
            z=(0,)+row
            r,t=third(z)
            r2,_=third((0,)+z)
            assert r-r2==t
            if n==3:
                assert t==int((z[1]&3,z[2]&3) in {(1,3),(3,2)})
            histogram[t]+=1
        results[n]=dict(sorted(histogram.items()))
    return results

def track(g,w,sign):
    z=(R.read(g),R.read(w))
    free=((0,)*len(w),R.read(w))
    ans=[]
    for t in range(4):
        v=amounts(z[1])
        q=amounts(free[1])
        if t<3:assert v==q
        assert v[0]==q[0] and v[3]==q[3] and v[1]-q[1]==v[2]-q[2]
        ans.append([t*sign,*map(R.out,z),*v,R.out(free[1]),v[2]-q[2]])
        z=R.step(z,sign)
        free=R.step(free,sign)
    return ans

if __name__=="__main__":
    pairs=[("300","003","036",1,-1),("804","048","162",-1,-1),
           ("3000","0030","0936",1,-2)]
    traces=[]
    for g,h,w,s,d in pairs:
        assert h in g+g
        a,b=track(g,w,s),track(h,w,s)
        assert a[-1][-1]==d and b[-1][-1]==0
        traces.extend([a,b])
    for g,h in [("12","21"),("84","48")]:
        x=(R.read(g),(0,0))
        y=(R.read(h),(0,0))
        assert x!=y and R.step(x)==R.step(y)
    print(json.dumps(dict(columns=["t","upper","lower","M","C","R","H","free_lower","R_minus_free"],
                          witnesses=traces,local=proof_table(),reduced=reduced(),split_loss=all_z()),indent=2))

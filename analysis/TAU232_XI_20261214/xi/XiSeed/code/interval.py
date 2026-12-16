"""Bit-parallel update. Each mask stores positive components, indexed by node."""
import csv,sys,itertools
from pathlib import Path
from collections import Counter
D=Path(sys.argv[1])
def initial(n):
    mask=(1<<n)-1
    def ring(a):return (a&mask)|(a>>n)
    def rot(a):return ring(a<<1)
    def back(a):return (a>>1)|((a&1)<<(n-1))
    def evolve(h):
        P=M=0  # active gates, previous events count tracked via their mask
        x,y,u,v=h
        history=[]
        for t in range(4*n+1):
            add=(x^u)&(y^v)&(x^y)&(~P)
            if add:
                P|=add
                if P.bit_count()>2:return False
                history.append((t,add))
            swap=(x^y)&P
            z=(rot(u),back(v),x^swap,y^swap)
            if z==(x,y,u,v):
                return P.bit_count()==2 and ring(P<<(n//2))==P and sum(s.bit_count() for s in z)==2*n
            if not P and t>=2*n:return False
            x,y,u,v=z
        return False
    def block(start,m,sign):
        lo=hi=0
        for i in range(start,start+m):
            j=(sign*(i//2))%n
            if i%2:hi|=1<<j
            else:lo|=1<<j
        return lo,hi
    W=Counter();ok4=set();goals=Counter()
    for m in range(1,2*n):
        a=[block(i,m,1) for i in range(2*n)]
        b=[block(i,m,-1) for i in range(2*n)]
        for i,(p,q) in enumerate(a):
            for j,(r,s) in enumerate(b):
                h=(p^mask,r,q^mask,s);yes=evolve(h)
                assert yes==((i-j)%4==0)
                W[m]+=yes
                if yes and n==4:ok4.add(h)
    assert all(v==n*n for v in W.values())
    if n==4:
        for h in itertools.product(range(mask+1),repeat=4):
            assert evolve(h)==(h in ok4)
    return W
table={(int(r['n']),int(r['distance'])):int(r['seeds']) for r in csv.DictReader(open(D/'A6.csv'))}
total=0
with open(D/'A7.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow('n m interval_pairs formula backward forward error tolerance verdict'.split())
    for n in range(4,17,2):
        W=initial(n)
        for m,num in W.items():
            assert num==table[n,m*2]
            total+=4*n*n
            w.writerow([n,m,4*n*n,n*n,table[n,m*2],num,0,0,'pass'])
print('A7, all interval pairs',total,'plus 65536 arbitrary configurations at n=4')

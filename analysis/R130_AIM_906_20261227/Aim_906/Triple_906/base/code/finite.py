"""All 4^9 states, both signs of each rule, exact stabilized observation partitions."""
import csv,sys
from pathlib import Path
from itertools import product
assert __debug__
def around(i,offsets):
    return sum(1<<((i%3+u)%3+3*((i//3+v)%3))for u,v in offsets)
ns=[around(i,((1,0),(-1,0),(0,1),(0,-1)))for i in range(9)]
ds=[around(i,product([-1,1],repeat=2)) for i in range(9)]
def compress(keys):
    lookup={}
    ls=[lookup.setdefault(k,len(lookup))for k in keys]
    return ls,len(lookup)
def sweep(m):
    U=range(1<<18)
    f=[sum(1<<i for i in range(9)if not x&ds[i]and 1<=(x&ns[i]).bit_count()<=m) for x in range(512)]
    nb=[sum(1<<i for i in range(9)if ns[i]&x)for x in range(512)]
    nxt=[(z&511)<<9|((z>>9)^f[z&511])for z in U]
    pre=[((z&511)^f[z>>9])<<9|z>>9 for z in U]
    assert all(nxt[pre[z]]==pre[nxt[z]]==z for z in U)
    for neutral in (1,2,3):
        obs=[];target=bytearray()
        for z in U:
            p=z>>9;x=z&511
            q=[p&~x,x&~p,p&x]
            obs.append(q.pop(neutral-1))
            target.append(int(bool(nb[q[0]]&q[1])))
        for extra in (0,1):
            labs,n=compress(obs if not extra else [(((z>>9)|(z&511))<<9)+obs[z]for z in U])
            radius=0
            while True:
                seen=bytearray(n)
                for k,r in zip(labs,target):seen[k]|=1<<r
                mixed=sum(seen[k]==3 for k in labs)
                new,nn=compress((labs[pre[z]],labs[z],labs[nxt[z]])for z in U)
                yield [m,neutral,extra,radius,n,seen.count(3),mixed,int(nn==n)]
                if nn==n:break
                assert nn>n
                labs,n=new,nn;radius+=1
with (Path(sys.argv[1])/'finite.csv').open('w',newline='')as fp:
    w=csv.writer(fp,lineterminator='\n');w.writerow('mode tracked total_support radius classes ambiguous_classes ambiguous_states stable'.split())
    for m in (1,2):
        for r in sweep(m):
            w.writerow(r)
            if r[-1]or r[3]==0:print(*r,flush=True)

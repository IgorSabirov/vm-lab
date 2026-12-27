"""Same source words, same positive and negative ages 1..7, moving charges."""
import json,sys
from collections import defaultdict,Counter
from pathlib import Path
from itertools import combinations
import Hybrid_906 as H
sys.path.insert(0,'memory')
from check_memory import starts,K,charge,rot

def analyze(d):
    rows=defaultdict(list)
    moved=0; shift=0; seen=set(); old=0
    for z in starts:
        u=H.named(tuple(int(c,16)for c in z))
        x=bytes(H.word(u))
        for j in range(1,8):
            y=H.step(u) if d==1 else H.undo(u)
            w=bytes(H.word(y))
            key=K(x)
            old+=key in seen;seen.add(key)
            q=charge(w)
            moved+=q!=charge(x)
            shift+=q!=charge(tuple(int(c,16)for c in z))
            rows[K(w),q].append((z,j,key,x))
            x=w;u=y
    pairs=[(a,b) for group in rows.values() for a,b in combinations(group,2)]
    graph=defaultdict(set)
    for a,b in pairs:
        graph[a[2]].add(b[2]);graph[b[2]].add(a[2])
    bit={}
    bip=True
    for u in graph:
        if u in bit:continue
        bit[u]=0;q=[u]
        for p in q:
            for k in graph[p]:
                if k not in bit:
                    bit[k]=1-bit[p];q.append(k)
                if bit[k]==bit[p]:bip=False
    hist=Counter(map(len,rows.values()))
    out={'steps':7*len(starts),'obs_bucket_sizes':hist,'pairs':len(pairs),
         'changing_charge':moved,'charge_not_initial':shift,'equalities':old,
         'same_previous_K':sum(a[2]==b[2]for a,b in pairs),'one_bit_exists':bip}
    def pal(w,c):
        x=(0,1,4,5)[c]
        return rot(bytes((s&5 if s&5!=x else 0)+(s&10 if s&10!=2*x else 0)for s in w))
    out['blind_by_deletion']={c:sum(pal(a[3],c)==pal(b[3],c) for a,b in pairs) for c in (1,2,3)}
    out['same_previous_K_example']=next([(x[0],x[1]) for x in (a,b)]for a,b in pairs if a[2]==b[2]) if out['same_previous_K'] else None
    return out
if __name__=='__main__':
    print(json.dumps({str(d):analyze(d)for d in (1,-1)},indent=2))

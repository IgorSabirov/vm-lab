"""Recover a cell permutation from known initial masks and pairs of lengths.
Does not read a target permutation. Uses only the original QI and I Q^-1
from Hybrid_906. Example: python3 recover.py measurements.json 46
"""
import json,sys
from functools import lru_cache
from itertools import permutations,product
from multiprocessing import Pool
from pathlib import Path
import Hybrid_906 as H

A=(1,4,5)
B=(2,8,10)
C=tuple(sorted(i+j for i in A for j in B))
@lru_cache(None)
def f(w):
    return bytes(H.word(H.forward(H.named(w),(1,-1))))
@lru_cache(None)
def g(w):
    return bytes(H.word(H.backward(H.named(w),(1,-1))))

def search(args):
    permA,permB,start,trace=args
    counts=[0]*len(trace)
    late=[]
    p=bytearray(256)
    q=bytearray(256)
    for i,k in zip(A+B,permA+permB):
        p[i],q[k]=k,i
    for c in permutations(C):
        for i,k in zip(C,c):
            p[i],q[k]=k,i
        z=v=start
        for j,(fp,bm) in enumerate(trace):
            z=f(z)
            if len(z)!=fp:
                break
            z=z.translate(p)
            v=g(v.translate(q))
            if len(v)!=bm:
                break
            counts[j]+=1
            if j>=len(trace)-2:
                late.append((j+1,p[:16].hex().upper()[1::2]))
    return counts,late

def run(initial,obs):
    w=bytes(int(x,16) for x in initial)
    pairs=[(a,b,w,obs) for a,b in product(permutations(A),permutations(B))]
    with Pool(4) as pool:
        ret=pool.map(search,pairs)
    totals=list(map(sum,zip(*(item[0] for item in ret))))
    late=sorted(cand for _,rows in ret for cand in rows)
    return dict(start=initial,counts=totals,final_two_radii=late)
if __name__=='__main__':
    given=json.loads(Path(sys.argv[1]).read_text())
    print(json.dumps(run(sys.argv[2],given[sys.argv[2]]),indent=2))

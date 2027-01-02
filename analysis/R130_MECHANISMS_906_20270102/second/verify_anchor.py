"""Measure over two or three first rewrite tokens, weight normalized by 256**6.
Uses the adjacent blocks.py and check_ensemble.py.
"""
from itertools import product
from collections import Counter
from blocks import X,Y,U,V,split,merge,blocks,tbl
S3, SC = (1,1,0,0), (2,2,0,0)
names=['S+', 'S-', 'G+', 'G-']
hist=[Counter({0:2*256**4}) for _ in names] # preceding raw member merges with this member
branch=[Counter() for _ in names]
cancel=[0]*4
for (a,x,wx),(b,y,wy),(c,z,wz) in product(blocks,repeat=3):
    if (a[-1],b[0]) in merge or (b[-1],c[0]) in merge: continue
    left=a[0] in (Y,V)
    right=c[-1] in (X,U)
    depth=len(a)+len(b)+len(c)+left+right
    assert depth<=6
    w=wx*wy*wz*(255**(left+right))*256**(6-depth)
    q=x+y+z
    transfers=[tbl[q[i],q[i+1]] for i in range(len(x)+1)]
    for j in range(4):
        amount=pos=neg=0
        for anchor in range(len(x)):
            v=transfers[anchor][j]
            t=transfers[anchor+1][j]
            if v in split:
                branch[j]['3' if v==S3 else 'C']+=w
                pos+=1
            if (v,t) in merge:
                branch[j]['12' if v==X else '84']+=w
                neg+=1
        cancel[j]+=w*min(neg,pos)
        hist[j][pos-neg]+=w
for i,name in enumerate(names):
    assert set(hist[i])=={-1,0,1} and sum(hist[i].values())==2**48
    print(name,[branch[i][e] for e in ['3','C','12','84']],cancel[i],[hist[i][e] for e in [-1,0,1]],hist[i][1]-hist[i][-1])

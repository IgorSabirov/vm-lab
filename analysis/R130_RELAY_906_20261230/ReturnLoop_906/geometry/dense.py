from itertools import product
from collections import Counter,defaultdict
from math import comb
import csv,sys
from pathlib import Path
ops=(0,2,1,3),(0,2,3,1)
inv=(0,2,1,3),(0,3,1,2)
def read(w):return tuple(((c&1)|((c&4)>>1),((c&2)>>1)|((c&8)>>2))for c in map(lambda x:int(x,16),w))
def show(w):return ''.join(format((a&1)+2*(b&1)+2*(a&2)+4*(b&2),'X')for a,b in w)
def I(w):
 v=[]
 for i,(a,b)in enumerate(w):
    x,y=w[(i+1)%len(w)];l,h=w[i-1]
    if a==b==1:v.extend([(1,0),(0,1)])
    elif a==b==2:v.extend([(0,2),(2,0)])
    elif (a,b,x,y)==(1,0,0,1):v.append((1,1))
    elif (a,b,x,y)==(0,2,2,0):v.append((2,2))
    elif (l,h,a,b)not in [(1,0,0,1),(0,2,2,0)]:v.append((a,b))
 return tuple(v)
def Q(w,s):return tuple((w[(i+s)%len(w)][0],b)for i,(a,b)in enumerate(w))
def L(w,s):
 k=ops if s>0 else inv
 return tuple((k[int(bool(b))][a],k[int(bool(a))][b])for a,b in w)
def G(w,s=1):return L(Q(I(w),1),1)if s>0 else I(Q(L(w,-1),-1))
def poids(w):return ''.join(str(sum(c>>i&1 for c in u))for i in (0,1)for u in zip(*w))
def orb(w):return min((w[i:]+w[:i]for i in range(len(w))),key=show)
def MM(w):return tuple(sum(bool(c)for c in u)for u in zip(*w))


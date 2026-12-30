"""Exact profile and labelled passages from ReturnLoop_906."""
import csv,sys,math
from pathlib import Path
from fractions import Fraction
from collections import defaultdict,Counter
from itertools import combinations,chain
import dense,verify
dense.law='G'
def sig(z):
    n,p,j=verify.profile(tuple(verify.decode(m)for m,a,b in z))
    return tuple(Fraction(j0,p)for j0 in j)
def cut(z):
    return ''.join(format(x[0],'X')for x in z)
def geom(z):
    return ''.join(str(int(bool(m&5))+2*bool(m&10))for m,a,b in z)
def rot(w):return min(w[i:]+w[:i]for i in range(len(w)))
def marks(y,s):
    m=[]
    for i,(v,a,b) in enumerate(y):
        t,j,k=y[(i+1)%len(y)]
        if a!=None and b!=None and v!=(12 if s==1 else 3):m.append((a,b,(v>>2)&1,(v>>3)&1))
        if s==1 and v==8 and t==4:m.append((j,b,1,1))
        if s<0 and v==1 and t==2:m.append((a,k,0,0))
    return sorted(m)
def weight(w):return verify.weight(verify.parse(w))

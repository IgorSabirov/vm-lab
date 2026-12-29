"""Columns in the freely generated named space, indexed by exact reduced names."""
from law import *
from collections import Counter,defaultdict,deque
from itertools import product,combinations,chain
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as F
import csv,json,sys
def save(dest,header,rows):
    with dest.open('w',newline='')as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split());w.writerows(rows)
def words(n):return (''.join('%X'%x for x in w)for w in product(range(16),repeat=n))
class Kernel:
    def __init__(self,n,h,law):
        self.R=Ring.__new__(Ring);self.h=h;self.law=law
        self.R.names=[];self.R.index={}
        for i in range(n):self.R.put('atom',i)
        self.cols={};self.edges={};self.n=n
    def name(self,w):
        return tuple((i,int(c,16))for i,c in enumerate(w))
    def state(self,z):
        def term(k):
            kind,*q=self.R.names[k]
            if kind=='atom':return ('atom',q[0])
            return (dict(L='l',R='r',pair='v')[kind],*(term(j)for j in q))
        return tuple((term(k),v)for k,v in z)
    def power(self,P,t):
        # Rescale the denominator with the INVARIANT numbers of occupied ports.
        k=min(counts(next(iter(P))))
        self.R.k=k;self.R.D=4**k
        d=1 if t>0 else -1
        for _ in range(abs(t)):
            Q={}
            for x,a in P.items():
                ix=x,d
                if ix not in self.edges:
                    self.edges[ix]=list(self.R.edges(x,self.law,d))
                for y,b in self.edges[ix]:
                    Q[y]=add(Q.get(y,O),mul(a,b))
            P={y:a for y,a in Q.items()if a!=O}
        return P
    def col(self,x,d):
        if (x,d)not in self.cols:
            y=self.power({x:E},2*self.h*d)
            assert sum(map(norm,y.values()))==self.D(x)**2 and all(counts(z)==counts(x) for z in y)
            self.cols[x,d]=y
        return self.cols[x,d]
    def D(self,x):return (4**min(counts(x)))**(2*self.h)
    def component(self,x,d,limit):
        seen={1:set(),-1:set()};todo=deque([(x,d)])
        seen[d].add(x)
        while todo:
            z,f=todo.popleft()
            for y in self.col(z,f):
                if y not in seen[-f]:
                    seen[-f].add(y);todo.append((y,-f))
                    if len(seen[-f])>limit: return None
        L=sorted(seen[1]);R=sorted(seen[-1]);n=len(L)
        assert n==len(R)
        m=[[self.col(x,1).get(y,O) for x in L]for y in R]
        for j,row in enumerate(m):
            assert [conj(self.col(R[j],-1).get(x,O)) for x in L]==row
            for i in range(j+1):
                assert dot(row,tuple(map(conj,m[i])))==((self.D(x)**2,0)if i==j else O)
        return L,R,m

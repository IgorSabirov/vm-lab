"""Exact third raw moment of the centred two-neighbour difference / n for n>=7."""
import numpy as np
from collections import Counter
from fractions import Fraction

def local(law,lower):
    # alphabet = four bits above + two flags of occupation below
    k = 64 if lower else 16
    v = np.arange(k, dtype=np.int64)
    w = np.array([3**(int(j)>>4).bit_count() for j in v],dtype=np.int64)
    u = v.copy()
    # L inverse as a pair of cycles in G, transpositions in control S
    for j in range(k):
        a,b = j&5, j&10
        if law == 'G' and a and b:
            a = {1:5,4:1,5:4}[a]
            b = {2:10,8:2,10:8}[b]
        else:
            a = {1:4,4:1}.get(a,a)
            b = {2:8,8:2}.get(b,b)
        u[j]=a+b+(j&48)
    assert sorted(u)==list(v)
    def score(l,r):
        return ((l==3)|(l==12)).astype(np.int64) - (((l==1)&(r==2))|((l==8)&(r==4))).astype(np.int64)
    # entries of Q^{-1} L^{-1} z
    h=(u[:,None]&21) | (u[None,:]&42)
    x=score(h[:,:,None],h[None,:,:])-score(v[None,:,None],v[None,None,:])
    assert np.einsum('ijk,i,j,k',x,w,w,w)==0
    return x,w

def term(x,w,a,b):
    # sum weights over 3+a+b independent letters. State retains last two letters.
    times=Counter((0,a,a+b))
    z=w[:,None]*w[None,:]
    for j in range(a+b+1):
        z=np.einsum('ij,ijk,k->jk',z, x**times[j], w)
    return Fraction(int(z.sum()),int(w.sum())**(3+a+b))

def total(law,lower):
    x,w=local(law,lower)
    c=Fraction(0)
    for a in range(3):
        for b in range(3):
            m=1 if a==b==0 else (3 if a*b==0 else 6)
            e=term(x,w,a,b)
            c+=m*e
            print(law,lower,a,b,m,e,m*e)
    print('C3',law,lower,c,float(c))
    return c

if __name__=='__main__':
    for low in (True,False):
        for law in 'GS':
            total(law,low)

"""Conjugacy H is implemented directly as a relabeling of ports, without using transport."""
import core as c
from itertools import product
from collections import Counter
import csv
def H(b,w):
    n=len(b)
    def row(x):return [(x[(-i-1)%n]&5)|(x[-i%n]&10) for i in range(n)]
    return row(b),row(w)
def key(x):return bytes(a+16*b for a,b in zip(*x))
def same(x,y):
    a=key(x);b=key(y)
    return len(a)==len(b) and a in b+b
def inputs(n):
    for w in product(range(256),repeat=n):
        yield [a&15 for a in w],[a>>4 for a in w]
def main():
    for n in (1,2):
        bad=Counter();count=0
        for b,w in inputs(n):
            x=b,w
            assert H(*H(*x))==x
            for law in 'SG':
                p=c.step(*x,1,law);m=c.step(*x,-1,law)
                assert same(c.step(*p,-1,law),x) and same(c.step(*m,1,law),x)
                if len(p[0])!=len(m[0]):bad[law,'same start lengths']+=1
                y=c.step(*H(*x),-1,law)
                if not same(H(*p),y):bad[law,'H state']+=1
            count+=1
        assert bad['S','H state']==0 and (n==1 or bad['G','H state']>0)
        print(n,count,dict(bad),flush=True)
    for b,w in [('03','00'),('80C','381')]:
        x=c.parse(b),c.parse(w)
        y=c.step(*x,-1,'S')
        z=c.step(*y,1,'S')
        assert same(x,z)
        print('minus then plus',b,w,*[c.hx(a) for a in y],*[c.hx(a) for a in z],'rotation OK')
if __name__=='__main__':main()

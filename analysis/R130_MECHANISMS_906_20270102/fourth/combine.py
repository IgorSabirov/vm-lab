"""Reconstruct four branch means and all sizes from integer seam certificates."""
from fractions import Fraction as F
import sys
a={};events={}
for law in 'GS':
    for s in (1,-1):
        p=[list(map(int,l.split())) for l in open('full'+law+str(s)+'.log')]
        def values(n):
            return [sum((F(r[i],256**r[0]) if r[0]<=n else 0)+(F(r[i+4],256**n) if r[0]==n else 0) for r in p) for i in range(2,6)]
        t=values(32)
        for n in range(2,33):
            v=values(n)
            events[law,s,n]=v
            a[law,s,n]=v[0]+v[1]-v[2]-v[3]
            assert all(x>=0 and (x*256**n).denominator==1 for x in v)
        print(law,s,t,a[law,s,32],float(a[law,s,32]), 'bits',a[law,s,32].denominator.bit_length()-1)
    d=a[law,-1,32]-a[law,1,32]
    print('gap',law,d,float(d), 'bits',d.denominator.bit_length()-1)
for n in range(2,33):
    assert events["S",1,n] == [events['S',-1,n][i] for i in [1,0,3,2]]
    assert a['S',1,n]==a['S',-1,n]
    d=a['G',-1,n]-a['G',1,n]
    e=d-a['G',-1,32]+a['G',1,32]
    print(n, 'G gap',d, float(d), 'corr on 2^108 scale',e*2**108, 'sums all', *(a[l,s,n]*n*256**n for l in 'SG' for s in (1,-1)))
for law in 'SG':
    for s in (1,-1):
        print(law,s,'stable from',max(n for n in range(2,32) if a[law,s,n]!=a[law,s,32])+1)
if __name__=='__main__' and len(sys.argv)>1:
    for line in open(sys.argv[1]):
        n,r,d1,d2,d3,d4=map(int,line.split())
        assert a['SG'[r//2],[1,-1][r%2],n]*n*256**n==d4,(n,r,d4)
    print('Direct sums all OK')
for law in 'SG':
    for s in (1,-1):
        m=open('margin'+law+str(s)+'.log').read().split()
        assert list(map(F,m[2:]))==events[law,s,32]
        assert all(events[law,s,n]==events[law,s,32] for n in range(14,32))
assert all(a['G',-1,n]>a['G',1,n] for n in range(2,33))
print('All four long cylinder checks agree.')
third=[F(line.split('d3 ')[1]) for line in open('third.log') if line.startswith('G') and 'cylinders' in line]
second=[[1099511627776,1099511627776,18931201,4294967296],[1099511627776,2194728288256,4294967296,4846387456]]
second=[[F(v,2**48) for v in row] for row in second]
for t,(a,b) in enumerate([second,[third[:4],third[4:]],[events['G',1,32],events['G',-1,32]]],start=2):
    diff=[(1 if i<2 else -1)*(b[i]-a[i]) for i in range(4)]
    print('t',t,'3 C -12 -84 total, ppm',*('%.9f'%float(v*10**6) for v in diff+[sum(diff)]))

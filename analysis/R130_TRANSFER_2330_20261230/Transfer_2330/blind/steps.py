"""Inspect runs of observed differences. A repeated suffix is an empirical fit only."""
import csv
import sys
from math import gcd
from fractions import Fraction

def parse(path):
    with open(path) as f:
        rows=list(csv.DictReader(f))
        return [(int(row['t']),int(row['u'])) for row in rows]

def fitting_period(data, min_cycles=4):
    # Seek an event period p with t[i+p]-t[i] an affine function of cycle index,
    # and u[i+p]-u[i] constant. Different phases can have different affine offsets.
    n=len(data)
    for p in range(1,n//min_cycles+1):
        first = n - min_cycles*p
        du=data[-1][1]-data[-1-p][1]
        dt2=data[-1][0]-2*data[-1-p][0]+data[-1-2*p][0]
        def valid(i):
            return (data[i+p][1]-data[i][1] == du and
                    data[i+2*p][0]-2*data[i+p][0]+data[i][0] == dt2)
        if any(not valid(i) for i in range(n-2*p-1,first-1,-1)): continue
        if any(data[i+p][1]-data[i][1]!=du for i in range(n-2*p,n-p)):continue
        while first>0 and valid(first-1): first-=1
        yield p,first,du,dt2
        return

def report(data,detail=False):
    print('changes',len(data)-1,'initial',data[:8],'last',data[-8:])
    for p,first,du,dt2 in fitting_period(data):
        print('period',p,'initial index',first,'cycles',(len(data)-first)//p,
              'delta u',du,'delta2 t',dt2,'k', Fraction(du**2,dt2) if dt2 else '?')
        x,y=data[first]; x1,y1=data[first+p]
        print('t(j) =',x,'+',x1-x,'j +',dt2,'* j(j-1)/2, u(j) =',y,'+',du,'j')
        if detail:
            for i in range(first,first+p):
                t,u=data[i]
                print(i-first,t,u,data[i+p][0]-t,'gap',data[i+1][0]-t,
                      'delta_gap', data[i+1+p][0]-data[i+p][0]-data[i+1][0]+t)
        return
    print('No periodic suffix with enough repetitions found.')
if __name__=='__main__':
    for path in sys.argv[1:]:
        print(path)
        report(parse(path),True)

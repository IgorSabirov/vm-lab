"""Exact derivative signs on (0,1), no floating point or model dynamics."""
from pathlib import Path
from fractions import Fraction as F
from math import comb
import csv,sys
def derivative(rows):
    m=len(rows[0]['colors'])
    # Multiply the probability by 3^(m+1) before expanding.
    a=[0]*(m+1)
    for row in rows:
        if not row['class'].endswith('A'): continue
        for c in '123':
            n=row['colors'].count(c)
            for j in range(n+1):
                a[m-n+j]+=comb(n,j)*3**(n-j)*(-2)**j
    d=[i*v for i,v in enumerate(a) if i]
    # q(x)=(1+x)^(m-1)*P'(x/(1+x)), scaled by 3^(m+1).
    q=[sum(d[i]*comb(m-1-i,j-i) for i in range(j+1)) for j in range(m)]
    return a,q
def main():
    rows=list(csv.DictReader(open(Path(__file__).resolve().parent/'results/all.csv')))
    for p in ('906','7BC','46980'):
        a,q=derivative([r for r in rows if r['support']==p and r['sign']=='1'])
        assert (a,q)==derivative([r for r in rows if r['support']==p and r['sign']=='-1'])
        print(p,a,q)
        if p=='906':assert min(q)>=0 and q[0]>0
        if p=='46980':assert max(q)<=0 and q[0]<0
        if p=='7BC':
            assert all(t<0 for t in q[:3]) and all(t>0 for t in q[3:5]) and q[5]==0
            for e,sign in [(F('0.662629603648'),-1),(F('0.662629603649'),1)]:
                assert sign*sum(j*t*e**(j-1) for j,t in enumerate(a) if j)>0
if __name__=='__main__':main()

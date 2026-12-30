"""Test timing laws of the two indigenous currents as *single* unlabelled streams."""
from confirm import *
from fractions import Fraction
from math import gcd
def audit(r,E,xy):
    T,V,h,k=r['duration0'],r['duration_slope'],r['passages_per_pair'],Fraction(r['kappa'])
    assert k==Fraction(V,h*h)
    base=[(a,b)for a,b,i,j,x,y in E if 10*x+y==xy]
    m=len(base)
    if not m:return [0]*2+['']*8
    full=base+[(a+b+T,b+V)for a,b in base]
    assert all(y>x and u>=v for (x,v),(y,u)in zip(full,full[1:]))
    def q(i):
        t,p=divmod(i,m);a,b=base[p];return a+b*t+T*t+V*t*(t-1)//2
    # For fixed residue i mod m, a second difference at lag l is affine in block number.
    for l in range(1,m+1):
        values={q(i+2*l)-2*q(i+l)+q(i) for i in range(2*m)}
        if len(values)==1:break
    D,=values
    assert Fraction(D,l*l)==Fraction(V,m*m)
    gaps=[q(i+l+1)-q(i+l)-q(i+1)+q(i)for i in range(2*m)]
    assert gaps[:m]==gaps[m:]
    a=gcd(*gaps)
    assert Fraction(D,l*l)*Fraction(m*m,h*h)==k
    return [m,l,D,a,min(gaps),str(Fraction(D,l*l)),str(Fraction(a*a,D)),str(Fraction(m,h)),q(0),' '.join(str(q(i))for i in range(7))]
def run():
    src=list(csv.DictReader(open('inputs/orbits.csv')))
    rows=[];memo={}
    for w,ref in [('7BC',False),('46980',False)]+[(r['representative'],True)for r in src]:
        for s in (1,-1):
            r=induct.find(w,s);E,I=body(r)
            for xy in [13,31]:
                z=audit(r,E,xy)
                rows.append([w,s,int(ref),r['kappa'],xy,r['duration0'],r['duration_slope'],r['passages_per_pair'],*z])
                if ref:memo.setdefault((s,xy),[]).append(z)
    write('clocks','word sign orbit kappa colors T slope h pulses lag D gcd min_increment D_over_lag2 gcd2_over_D pulses_over_h first first_seven',rows)
    for s in [1,-1]:
        for xy in [13,31]:
            print(s,xy,Counter((r[3],r[8],r[9],r[13],r[14])for r in rows if r[2] and r[1]==s and r[4]==xy))
if __name__=='__main__':run()

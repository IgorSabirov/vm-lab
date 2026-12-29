"""Read only the certified tail for the algebraic raw-contact test.
Usage: python3 -B raw.py path/to/certificates.json > raw.csv
"""
import csv, json, sys
from fractions import Fraction
from math import gcd
from pathlib import Path

def infer(at, m):
    # at(i) returns only a timestamp. m bounds candidate lags on the tail.
    def delta(i, lag):
        return at(i+lag)-at(i)
    def quadratic(i, lag):
        return delta(i+lag,lag)-delta(i,lag)
    def slope(i, lag):
        return delta(i+1,lag)-delta(i,lag)
    for lag in range(1,m+1):
        D=quadratic(0,lag)
        if D>0 and all(quadratic(i,lag)==D for i in range(1,2*m)):
            # Two periods suffice because quadratic(i,lag) is affine on each residue mod m.
            G=[slope(i,lag) for i in range(lag)]
            assert min(G)>=0 and sum(G)==D
            amin=min(x for x in G if x>0)
            agcd=gcd(*G)
            return lag,D,amin,agcd,Fraction(amin**2,D),Fraction(agcd**2,D)
    raise AssertionError('No positive constant second difference')

def check(row, calendar):
    m=len(calendar)
    assert m>=1
    a,b,d=[row[x] for x in ('anchor','duration0','duration_slope')]
    def at(i):
        k,r=divmod(i,m)
        t,v,_=calendar[r]
        return a+b*k+d*k*(k-1)//2+t+v*k
    lag,D,amin,agcd,kmin,kgcd=infer(at,m)
    assert D*m*m==d*lag*lag
    slopes=[];initial_gaps=[]
    for i in range(m):
        g0=at(i+1)-at(i)
        g1=at(i+m+1)-at(i+m)
        assert g0>=1 and g1>=g0
        if g1==g0:assert g0==1
        slopes.append(g1-g0)
        initial_gaps.append(g0)
    g=row['delta_L']
    assert sum(slopes)==d
    assert all(s%g==0 for s in slopes)
    mult=[s//g for s in slopes]
    low=min(u for u in mult if u>0)
    div=gcd(*mult)
    assert low==div==1
    assert sum(mult)==row['passages_per_pair']
    assert amin*m==agcd*m==g*lag
    assert kmin==kgcd==Fraction(row['kappa'])==Fraction(g*g,d)
    return [m,d,g,' '.join(map(str,initial_gaps)),' '.join(map(str,slopes)),
            ' '.join(map(str,mult)),low,div,lag,D,amin,agcd,kmin,kgcd,row['kappa']]

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    cert=json.loads(Path(sys.argv[1]).read_text())
    wr=csv.writer(sys.stdout,lineterminator='\n')
    wr.writerow(('word sign A B m d g gap_k0 slope multiples smallest gcd lag D min_gamma '
                 'gcd_gamma kappa_min kappa_gcd kappa_length').split())
    for r in cert:
        q=len(r['contacts'])//r['p']
        for j,v in enumerate(r['contacts']):
            wr.writerow([r['word'],r['sign'],j//q,j%q,*check(r,v)])

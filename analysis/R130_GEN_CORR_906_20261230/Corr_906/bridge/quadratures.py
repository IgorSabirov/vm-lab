"""Exact conversion to Hermitian colour quadratures. No phase intervention."""
from fractions import Fraction as F
import itertools as it,csv
from pathlib import Path
import os
os.chdir(Path(__file__).resolve().parent)
rows=list(csv.DictReader(open('cumulants.csv')))
with open('quadratures.csv','w') as f:
    w=csv.writer(f);w.writerow(['pattern','word','K6','K7_factor'])
    for seed in ('7BC','46980'):
        obs=[r for r in rows if r['pattern']==seed]
        assert len(obs)==64
        for choice in it.product('XY',repeat=6):
            a=b=c=d=F(0)
            for r in obs:
                ph=sum(0 if t=='X' else (-1 if x=='1' else 1) for t,x in zip(choice,r['x']))%4
                p=[1,0,-1,0][ph];q=[0,1,0,-1][ph]
                x,y,z,v=[F(r[k]) for k in ('connected_real','connected_imag','Dconnected_real','Dconnected_imag')]
                a+=p*x-q*y;b+=q*x+p*y;c+=p*z-q*v;d+=q*z+p*v
            assert b==d==0
            w.writerow([seed,''.join(choice),a,c])

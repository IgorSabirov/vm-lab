"""No model, length, position, return map, colour or target is passed to infer or future."""
from fractions import Fraction
from math import gcd
import csv,sys
from pathlib import Path
from collections import defaultdict
def infer(x):
    m=len(x);base=m//2
    for r in range(1,m//8+1):
        d=x[-1]-2*x[-1-r]+x[-1-2*r]
        if d<0:continue
        if any(x[i+2*r]-2*x[i+r]+x[i]!=d for i in range(base,m-2*r)):continue
        y=[(x[i+r+1]-x[i+r])-(x[i+1]-x[i]) for i in range(m-2*r-1,m-r-1)]
        assert len(y)==r and sum(y)==d
        if min(y)<0:continue
        a=gcd(*y)
        return r,d,a,Fraction(a*a,d) if d else Fraction(0),Fraction(d,r*r),y
def future(x,r,d):
    x=x[:]
    for _ in range(256):x.append(2*x[-r]-x[-2*r]+d)
    return x[-256:]
def diff(x):return x[2]-2*x[1]+x[0]
def main(dst):
    f=csv.reader((dst/'timestamps.csv').open());next(f)
    trains={}
    all_b=defaultdict(list)
    for cohort,w,l,s,a,b,channel,*ts in f:
        x=list(map(int,ts))
        assert all(u<v for u,v in zip(x,x[1:]))
        trains[cohort,w,l,s,a,b,channel]=x
        if cohort!='alias':
            all_b[cohort,w,l,s,a,'*',channel]+=x
    for key,ts in all_b.items():
        assert len(ts)==len(set(ts))
        trains[key]=sorted(ts)[:1280]
    with (dst/'blind.csv').open('w')as f:
        o=csv.writer(f);o.writerow('cohort word law sign A B channel prefix elapsed first_d2 last_d2 lag D gcd k_gcd k_index times_exact correct_next256 gamma'.split())
        for key,x in trains.items():
            for n in ((128,256,512,1024,8192) if len(x)>=8448 else (128,256,512,1024)):
                if len(x)<n+256:
                    o.writerow([*key,n,'short']+['']*10);continue
                train=x[:n];test=x[n:n+256]
                result=infer(train)
                meta=[*key,n,train[-1],diff(train[:3]),diff(train[-3:])]
                if not result:o.writerow(meta+['']*8);continue
                r,d,a,hg,hi,y=result
                pred=future(train,r,d)
                o.writerow([*meta,r,d,a,hg,hi,int(test==pred),sum(a==b for a,b in zip(test,pred)),' '.join(map(str,y))])
if __name__=='__main__':main(Path(sys.argv[1]))

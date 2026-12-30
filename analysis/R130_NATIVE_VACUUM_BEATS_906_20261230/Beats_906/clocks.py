"""Restore all distinct sampling strides of the same vacuum orbit. This is postprocessing."""
from laws import write
from math import gcd
from collections import Counter
import csv
from pathlib import Path
base=Path(__file__).resolve().parent
def run():
    rows=[];sheet=[]
    for n in range(1,129):
        m=2*n
        # Repeated additions in the measured length m for each relative stride.
        times={}
        for stride in range(m):
            x=stride;t=1
            while x:x=(x+stride)%m;t+=1
            assert t==m//gcd(m,stride)
            times[stride]=t
        hist=Counter()
        for a in range(m):
            for b in range(m):
                # b is signed modulo the period. All residues include reversed powers.
                delta=(a-b)%m
                hist[times[delta],1+(delta%2)]+=1
        for (T,P),num in sorted(hist.items()):
            phi=sum(gcd(i,T)==1 for i in range(1,T+1))
            assert num==m*phi
            rows.append([n,T,P,num])
        assert sum(hist.values())==m*m
        # Whether observing t mod n and t mod 2 formally gives all pairs.
        joint=len({(t%n,t%2)for t in range(m)})
        assert joint==(m if n%2 else n)
        sheet.append([n,joint,m,times[2%m],times[n],n%2])
    write('rates.csv','n list_meeting rotation_free_meeting stride_pairs',rows)
    write('returns.csv','n residues_joint residues_cartesian opposite_meeting half_turn_period half_turn_toggles',sheet)
    print('time sampling',sum(r[-1]for r in rows),'ordered stride pairs')
if __name__=='__main__':run()

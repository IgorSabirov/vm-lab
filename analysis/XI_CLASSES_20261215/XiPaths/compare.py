"""Run the compiled independent checker and compare every trajectory outcome."""
import csv
import sys
import subprocess
from itertools import combinations
from math import comb
from pathlib import Path
from Xi_paths import trace

def label(n,x,mode):
    outcome,log=trace(n,x,mode)
    if outcome!='target':
        return ({'cycle':0,'blank':1,'other':2}[outcome],0,0)
    y,_,b=log[-1]
    return (3,sum(u<<(n*i) for i,u in enumerate(y)),b)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Assertions required")
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow(['n','flips','starts','instant_only','latched_only','both_same_target',
                  'both_different_targets','neither'])
    with subprocess.Popen([str(Path(sys.argv[1]).resolve())],stdout=subprocess.PIPE,text=True) as proc:
        for n in range(4,13,2):
            for k in (2,4):
                stats=[0]*5
                for pos in combinations(range(4*n),k):
                    x=[0]*4
                    for i in pos:
                        x[i//n]|=1<<(i%n)
                    x=tuple(x)
                    i=label(n,x,False)
                    j=label(n,x,True)
                    assert tuple(map(int,next(proc.stdout).split()))==i+j,(n,k,pos)
                    if i[0]==j[0]==3:
                        stats[2+(i!=j)]+=1
                    elif i[0]==3: stats[0]+=1
                    elif j[0]==3: stats[1]+=1
                    else: stats[4]+=1
                assert sum(stats)==comb(4*n,k)
                out.writerow([n,k,comb(4*n,k),*stats])
                sys.stdout.flush()
        assert not proc.stdout.read() and proc.wait()==0

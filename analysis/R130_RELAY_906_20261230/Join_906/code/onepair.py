"""Two consecutive passages of the SAME pair. No third carrier."""
from pathlib import Path
from collections import Counter,defaultdict
import csv,itertools,sys
sys.path.insert(0,"bridge")
from pairlib import *
out=Path(sys.argv[1])
def controls1(r,i,d,g):
    for n,u in itertools.product(range(max(1,g-2),g+2),(3,2,1)):
        result=[]
        for c in (1,2,3):
            z=[[(),()] for _ in range(n)]
            z[0][i]=(1,c);z[0][1-i]=(2,u);z=list(map(tuple,z))
            ini=sym(z); start=sym(z if d>0 else mix(shift(z,1),r,1))
            ev=[]
            for j in range(g+1):
                z,e=walk(z,r,d)
                if e:ev.append((j,e[1-i][0],e[i][1]))
            if len(ev)!=2 or ev[0]!=(0,2,c) or ev[1][:2]!=(g,2):break
            result.append((ini,start,ev[-1][2]))
        if len(result)==3:
            assert all(fg(r[i],r[i+2],g,c,d)==A[2] for c,A in enumerate(result,1))
            return n,u,result
rows=[];stats=Counter();bad=defaultdict(set)
for r,i,d,g in itertools.product(rules,(0,1),(1,-1),range(1,9)):
    a=controls1(r,i,d,g)
    if a:
        n,u,res=a
        stats[d,g]+=1
        rows.append((*r,'AB'[i],d,g,n,u,*[q for row in res for q in row]))
        for k in (1,2,3):
            if len(set((j!=k,x[2]!=k)for j,x in enumerate(res,1)))<3:bad[r,i,d,k].add(g)
tab(out,'onepair','sA sB tA tB port sign gap N partner I1 start1 out1 I2 start2 out2 I3 start3 out3',rows)
print(stats)
for group in [(1,),(-1,),(1,-1)]:
 for g in (2,3,4,5,6,7,8):
    good=[r for r in rules if all(not any(x<=g for x in bad[r,i,d,1])for d in group for i in range(2))]
    print(group,g,len(good))

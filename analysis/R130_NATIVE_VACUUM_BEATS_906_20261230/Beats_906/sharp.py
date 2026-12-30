"""Post hoc proof checks. No fitting is used in the final case formula."""
from collections import defaultdict
from pathlib import Path
from laws import write
import csv
def first(n,d,r,s):
    if s>0:
        if d==0:return n+1 if r==3 else 1
        if r==3:return d+1
        if d==n-1 and r==1:return 1
        # d-1 free updates put us at distance 1
        return d+int((r+d)%2==0)
    if d==0:
        if r==1:return n+1
        if r==3:return 1
        return n-int(n%2==0)
    if r==3:return n-d+1
    # At distance n-1 there is a merge exactly for colour 1.
    k=n-1-d
    return n-d-int(k>0 and (r+k)%2==1)
def main():
    stats=defaultdict(list);losses=0
    with (Path(__file__).resolve().parent/'data/sectors.csv').open()as f:
        for q in csv.DictReader(f):
            n,d,a,b=[int(q[k])for k in ['n','d','A','B']]
            losses+=int(q['windows_equal']=='0')
            for sign,key in [(1,'first_p'),(-1,'first_m')]:
                v=first(n,d,a,sign) if a==b else 0
                assert v==int(q[key]),(q,v,sign)
                if v: stats[n,sign].append((v,d,a))
    rows=[]
    for (n,s),group in stats.items():
        assert len(group)==3*n
        mx=max(r[0] for r in group)
        at=[r for r in group if r[0]==mx]
        assert at==[(n+1,0,3 if s==1 else 1)]
        rows.append([n,s,len(group),mx,at[0][1],at[0][2],len(at),0])
    assert losses==49337 and len(rows)==256
    write('sharp.csv','n sign equal_inputs max_time d colour achievers formula_errors',rows)
    print('sharp n+1; all 150144 directed predictions match, different window sets',losses)
if __name__=='__main__':main()

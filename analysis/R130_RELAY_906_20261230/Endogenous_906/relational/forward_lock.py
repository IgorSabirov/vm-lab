"""Finite proof for 3+3, forward G. No trajectory cutoff, no schedule data.
Rows/cols of 3x3 torus carry two families of E time gaps.
"""
from itertools import product
from collections import Counter
from pathlib import Path
import csv

def upper_bound(steps, arrivals):
    """Sharp 3-step bound in a relaxed 1D chain, or None if impossible.
    Optional parity constraints are ignored. Forced odd endpoints
    at the same phase make the total shift even.
    """
    forced = [k for k in range(3) if arrivals[k]!=1]
    if any(not x for x in steps): return None
    start = forced[0] if forced else 0
    valid=[]
    for shift in product(*steps):
        fluctuation = 0
        for hop in (1,2,3):
            k=(start+hop)%3
            fluctuation+=shift[k]
            if k in forced and fluctuation%2: break
        else:
            valid.append(fluctuation)
    return max(valid,default=None)

def classify(p):
    # 3 is the zero residue. First three offsets pertain to A, last three to B.
    def a(i,j): return 1+(p[i%3]-j-1)%3
    def b(i,j): return 1+(p[3+j%3]+i-1)%3
    def mixed(i,j):
        x,y=a(i-1,j+1),b(i-1,j+1)
        u,v=a(i,j),b(i,j)
        R={(1,1):(1,), (2,2):(-1,0)}.get((x,y),(0,))
        H={(3,3):(0,1), (2,2):(-1,)}.get((u,v),(0,))
        forced=(u!=1 and a(i-1,j)!=1) or (v!=1 and b(i,j+1)!=1)
        return sorted({r+h for r,h in product(R,H) if not (forced and (r+h)%2)})
    d=[[mixed(i,j) for j in range(3)] for i in range(3)]
    rows=[upper_bound([d[i][-j] for j in range(3)],
                      [b(i,-j) for j in range(3)]) for i in range(3)]
    cols=[upper_bound([d[i][j] for i in range(3)],
                      [a(i,j) for i in range(3)]) for j in range(3)]
    if any(not shifts for row in d for shifts in row): category='cell'
    elif None in rows+cols: category='cycle'
    elif min(rows+cols)<0: category='negative'
    elif max(rows)==0 and max(cols)==0: category='bounded_both'
    elif max(rows)==0: category='bounded_rows'
    elif max(cols)==0: category='bounded_cols'
    else: category='unresolved'
    return rows,cols,category

if __name__=='__main__':
    counts=Counter()
    with Path(__file__).with_suffix('.csv').open('w',newline='',encoding='utf-8') as fh:
        w=csv.writer(fh)
        w.writerow(['p','q','row0','row1','row2','col0','col1','col2','reason'])
        for p in product([1,2,3],repeat=6):
            r,c,s=classify(p)
            counts[s]+=1
            w.writerow([''.join(map(str,p[:3])),''.join(map(str,p[3:])),*r,*c,s])
    print(sum(counts.values()),dict(counts))
    if sum(counts.values())!=729 or counts['unresolved']!=0: raise ArithmeticError(counts)

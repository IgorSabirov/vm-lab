from run import *
from collections import defaultdict
def mask(A,B):
    return ''.join(format((a%2)+2*(b%2)+4*(a//2)+8*(b//2),'X')for a,b in zip(A,B))
def rim(w):
    x=colors(w);return ''.join(a+b for a,b in zip(x[:3],x[3:]))
def canonical(w):
    x=rim(w)
    return min(''.join(x[(a*i+b)%6]for i in range(6))for a in (1,-1) for b in (0,3))
def allwords():
    return sorted(mask(A,B) for A in permutations([1,2,3]) for B in permutations([1,2,3]))
if __name__=='__main__':
    dest=Path(sys.argv[1]);dest.mkdir(exist_ok=True); runs=[(1,'flat',s,w,colors(w))for s in (1,-1)for w in allwords()]
    with (dest/'full.csv').open('w')as q, ProcessPoolExecutor(max_workers=4) as pool:
        wr=csv.writer(q,lineterminator='\n');wr.writerow('radius support ray seed colors direct_s shift_s orbit'.split())
        for row in pool.map(one,runs):
            wr.writerow([*row,canonical(row[3])]);q.flush()

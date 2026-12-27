"""R130, exact integer arithmetic. Tuples are oriented; only rotations are quotiented."""
from pathlib import Path
import csv, sys, io, zipfile
from math import gcd
root=Path(__file__).resolve().parents[1]
assert __debug__
def target():
    d=Path(sys.argv[1]); d.mkdir(exist_ok=True,parents=True); return d
def save(name,cols,rows):
    with (target()/(name+'.csv')).open('w',newline='',encoding='utf-8') as fp:
        w=csv.writer(fp,lineterminator='\n');w.writerow(cols.split());w.writerows(rows)
def get(name,archive='Time_K_906'):
    with zipfile.ZipFile(root/'inputs'/(archive+'.zip')) as z:
        return list(csv.DictReader(io.StringIO(z.read('data/'+name+'.csv').decode())))
def read(s):return tuple(int(i,16) for i in s)
def fmt(w):return ''.join(format(i,'X') for i in w)
def rot(w,j):return w[j:]+w[:j]
def cyclic(w):return min(rot(w,i) for i in range(len(w)))
def ch(w,k):return tuple(x&k for x in w)
def AB(w):return tuple(fmt(cyclic(ch(w,k))) for k in (3,12))
def sig(a,k):
    # bits 1 occupancy, 2 split, 4 oriented merge
    merge=(1,2) if k==3 else (8,4)
    return tuple((x!=0)+2*(x==k)+4*((x,y)==merge) for x,y in zip(a,rot(a,1)))
def signature(w):
    return tuple(zip(*(sig(ch(w,k),k) for k in (3,12))))
def key(w): return cyclic(signature(w))
def period(a):return next(i for i in range(1,len(a)+1) if rot(a,i)==a)
def count_fixed(a,b):
    d=gcd(period(a),period(b))
    c=gcd(period(sig(a,3)),period(sig(b,12)))
    assert d%c==0
    return d,c,d//c
def interact(w):
    # Parallel replacement blocks attached to their original left endpoints.
    blocks=[]
    for i,b in enumerate(w):
        if (w[i-1],b) in ((1,2),(8,4)):continue
        nxt=w[(i+1)%len(w)]
        if (b,nxt) in ((1,2),(8,4)):blocks.append(b+nxt)
        elif b==3:blocks.extend((1,2))
        elif b==12:blocks.extend((8,4))
        else:blocks.append(b)
    return tuple(blocks)
def stream(w,d):return tuple((u&5)|(v&10) for u,v in zip(rot(w,d),w))
def F(w):return cyclic(stream(interact(w),1))
def inv(w):return cyclic(interact(stream(w,-1)))
def T(w):
    return cyclic(interact(tuple(8*(b&1)+2*(b&2)+((b&4)>>1)+((b&8)>>3) for b in w)))

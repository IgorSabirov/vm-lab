"""Match exact clock partitions against central M1 times and check numerical errors."""
import csv,sys
from pathlib import Path
from collections import defaultdict
import dense
dense.law="G"
words=['6BD','E79','BD6','79E','D6B','9E7']
def raw(w,sign,h=8):
    z=dense.parse(w)
    out=[]
    for _ in range(h):
        y,z=dense.step(z,sign)
        e={(i,j) for mask,i,j in y if i!=None and j!=None and mask!=(12 if sign==1 else 3)}
        for l,(m,a,b)in enumerate(y):
            n,u,v=y[(l+1)%len(y)]
            if sign==1 and (m,n)==(8,4):e.add((u,b))
            if sign==-1 and (m,n)==(1,2):e.add((a,v))
        out.append(e)
    return out
def partitions(data):
    d=defaultdict(list)
    for w,row in data.items():d[row].append(w)
    return sorted(sorted(z) for z in d.values())
def mirror(w):
    return ''.join(format((int(w[(1-i)%3],16)&5)*2+(int(w[(1-i)%3],16)&10)//2,'X') for i in range(3))
def joint(a,b):return {w:(a[w],b[w])for w in words}
def marks(w,p,k):
    return tuple(''.join(str(int(p in e))for e in raw(w,s,k))for s in (1,-1))
groups={w:min(w,mirror(w))for w in words}
expected=partitions(groups)
here=Path(__file__).resolve().parent
data=Path(sys.argv[1])
ts=list(csv.DictReader(open(data/'ticks.csv')))
baseline=list(csv.DictReader(open(here/'ticks.csv')))
assert len(ts)==len(baseline)==64
for new,old in zip(ts,baseline):
    assert all(new[c]==old[c]for c in 'radius support ray seed colors'.split())
    for c in 'direct_s shift_s'.split():assert abs(float(new[c])-float(old[c]))<1e-10
error=max(abs(float(r['shift_s'])-float(r['direct_s'])) for r in ts)
print('maximum direct-shift residual, seconds',error)
assert error<1e-10
with open(data/'summary.csv','w')as f:
    w=csv.writer(f,lineterminator='\n');w.writerow('radius support ray abs6BD_ms absE79_ms difference_us mirror_error_s min_gap_us'.split())
    for R,k in [(1,'flat'),(1,'live'),(2,'flat'),(2,'live'),(1,'locked')]:
        for s in (1,-1):
            d={r['seed']:abs(float(r['shift_s']))for r in ts if (int(r['radius']),r['support'],int(r['ray']))==(R,k,s) and r['seed']!='original'}
            if k=='locked':
                assert abs(d['6BD']-d['E79'])<1e-10
                a=b=0
            else:
                a=max(abs(d[w]-d[mirror(w)])for w in words)
                b=1e6*min(abs(d[u]-d[v])for u in words for v in words if groups[u]!=groups[v])
                assert a<1e-10 and b>1
            w.writerow([R,k,s,d['6BD']*1e3,d['E79']*1e3,(d['6BD']-d['E79'])*1e6,a,b])
with open(data/'joint.csv','w')as f:
    w=csv.writer(f,lineterminator='\n');w.writerow('k word M1_group A1B0plus A1B0minus A0B2plus A0B2minus classes_E10 classes_E02 classes_M1E10 classes_M1E02'.split())
    for k in range(1,9):
        x={u:marks(u,(1,0),k) for u in words};y={u:marks(u,(0,2),k) for u in words}
        n=[len(partitions(z))for z in (x,y,joint(groups,x),joint(groups,y))]
        assert n[2]==3
        for u in words:w.writerow([k,u,groups[u],*x[u],*y[u],*n])
    assert partitions(x)==expected and n==[3,3,3,6]
print('central M1 & A1B0',expected)

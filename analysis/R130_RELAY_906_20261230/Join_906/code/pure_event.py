"""Check two impulse readings in an actual isolated square-lattice rule."""
from pathlib import Path
import sys,itertools,csv
sys.path.insert(0,'standalone')
from verify import patches,local,swap
R=(1,)
def record(z,s):
    a=list(patches(z if s==1 else swap(z),s,4,R))
    if s<0:a=[(q,p)for p,q in a]
    fire=[int((0,0)in local(q,R))for p,q in a]
    return fire,[int((0,0)in p)+2*int((0,0)in q)for p,q in a]
# Find two distinct preparations of the centre with the same first two
# local impulse times and readings. Noncentral seeds are identical.
orig=[(1,0),(0,1),(-1,0),(0,-1),(2,0),(0,2),(-2,0),(0,-2),(1,1),(1,-1),(-1,1),(-1,-1),(3,0)]
def find():
 for n in range(1,5):
    for pts in itertools.combinations(orig,n):
     for vals in itertools.product((2,1,3),repeat=n):
        data=[]
        for c in (2,3):
            z=dict(zip(pts,vals));z[0,0]=c
            sig,codes=record(z,1)
            if sig[:3]!=[1,0,1]:break
            assert (sig,codes)==record(z,-1)
            assert codes[2]//2==c//2
            data.append([str(z),''.join(map(str,sig)),''.join(map(str,codes))])
        if len(data)==2:return data
rows=find()
assert rows
print(rows)
with open(Path(sys.argv[1])/'impulse.csv','w')as f:
    w=csv.writer(f,lineterminator='\n');w.writerow(['seed','pulses','colours']);w.writerows(rows)

"""Verify the conditional transfer. These are outputs of the specified detector only."""
from pathlib import Path
import math,csv,sys
root=Path(__file__).resolve().parent
mode=sys.argv[1] if len(sys.argv)>1 else "conditional"
for name,n in [('pass',12),('conditional',192),('envelope',8)]:
    def table(folder):
        with open(root/folder/mode/(name+'.csv')) as f:return list(csv.reader(f))
    ref=table('results');new=table('build')
    assert len(ref)==len(new)==n+1 and ref[0]==new[0]
    for i,(a,b) in enumerate(zip(ref,new,strict=True)):
        for j,(u,v) in enumerate(zip(a,b,strict=True)):
            if u==v:continue
            if name=='pass' or j<{'conditional':5,'envelope':4}[name]:raise AssertionError((name,i,j,u,v))
            tol=1e-10 if name=='conditional' and j<7 else 1e-5
            assert math.isclose(float(u),float(v),abs_tol=tol,rel_tol=1e-11),(name,i,j,u,v)
print('Conditional B- projection verified')

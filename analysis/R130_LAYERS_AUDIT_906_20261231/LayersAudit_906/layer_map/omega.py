from pathlib import Path
import csv,sys,cmath,math,mpmath as mp
R=Path(sys.argv[1]);out=Path(sys.argv[2])
def data():
    with (R/'build/control/recovery.csv').open() as f:
        for q in csv.DictReader(f):
            v=tuple(int(a)-int(b) for a,b in zip(q['d_live'],q['d_template']))
            assert len(v)==72
            yield v[-1:]+v[:-1]
ds=set(data())
def value(d,w):
    r=cmath.exp(1j*w);b=(r-1)/2;z=0j
    for v in d:z=r*z+b*v
    return abs(z)
rows=[];mp.mp.dps=50
for n in (354,2937,95533):
    for power in (0,-12,-10,-8,-6):
        for direction in ([1,-1] if power else [0]):
            err=direction*mp.mpf(10)**power
            w=1+err
            factor=abs(mp.sin(36*w*(n+1))/mp.sin(36*w))
            mx=max(value(d,float(w)) for d in ds)
            rows.append([n,str(err),mp.nstr(factor,13),mp.nstr(mx*factor,12)])
with (out/'frequency.csv').open('w') as f:
    z=csv.writer(f,lineterminator='\n');z.writerow('n offset factor worst_amplitude'.split());z.writerows(rows)

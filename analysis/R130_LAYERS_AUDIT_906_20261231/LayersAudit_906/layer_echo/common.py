"""A single delay shared by both signs and all cases. Rank four is defined by the controller's enumeration order."""
from echo import *
with (root/'build/control/recovery.csv').open() as f:V=list(csv.DictReader(f))
assert len(V)==19944
rr={(int(r['id']),int(r['s'])):r for r in V}
cmd={}
for row in csv.DictReader(Path(sys.argv[3]).open()):
    if row['rank']!='4':continue
    i,s=int(row['id']),int(row['s']);rec=rr[i,s]
    cmd[rec['post0'],s]=row
assert len(cmd)==5016
rows=[];cases=[]
for s in (-1,1):
    r=cmath.exp(-1j*s)
    periods=[]
    for rec in V:
        if int(rec['s'])!=s:continue
        row=cmd[rec['post0'],s]
        g=tuple(int(a)-int(b) for a,b in zip(rec['d_live'],rec['d_template']))
        f=g[-1:]+g[:-1]
        b=tuple(ord(t)-52 for t in row['difference'])
        assert b+(0,)*max(0,P-len(b))==f+(0,)*max(0,len(b)-P)
        orig=abs(field(r,f))
        assert abs(abs(field(r,b))-orig)<1e-12
        cases.append([s,rec['id'],row['plan'],len(b),orig])
        periods.append(orig)
    assert len(periods)==9972
    for n in (0,1,10,100,1000,10000,100000):
        z,j=min((abs(math.sin(36*(k+1))/math.sin(36)),k) for k in range(n+1))
        v=[z*t for t in periods]
        rows.append([s,n,j,72*j,z,min(v),statistics.median(v),max(v),sum(t<1e-3 for t in v)])
        print(rows[-1])
for name,h,ls in [('common','sign max_wait_72 n additional_steps factor min median max below1e-3',rows),('fourth','sign id plan steps_including_trigger original',cases)]:
    with (out/(name+'.csv')).open('w') as st:
        z=csv.writer(st,lineterminator='\n');z.writerow(h.split());z.writerows(ls)

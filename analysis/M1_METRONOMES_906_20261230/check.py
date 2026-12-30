"""Rebuild from numeric measurements and independently check the published statements."""
import csv, hashlib, json, math, os, re, subprocess, sys, tempfile
from pathlib import Path
import numpy as np
if not __debug__:raise SystemExit('Use Python without -O')
os.chdir(Path(__file__).resolve().parent)
def rows(path):
    with open(path,newline='') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def close(a,b,tol=2e-8):return abs(float(a)-float(b))<tol
def compare(csv1,csv2):
    with open(csv1) as f,open(csv2) as g:
        for i,(x,y) in enumerate(zip(csv.reader(f),csv.reader(g),strict=True)):
            for s,t in zip(x,y,strict=True):
                assert s==t or close(s,t), (csv1,i,s,t)
def result(name):return rows(Path('results',name+'.csv'))
if Path('SHA256SUMS').exists():
    for line in Path('SHA256SUMS').read_text().splitlines():
        h,p=line.split('  ',1)
        assert sha(p)==h, p
log=Path('checks/pixels.log').read_text().splitlines()
files=list(Path('video/input').glob('*'))+list(Path('video/reference').glob('*'))
assert len(files)==21
for p in files:assert p.name+' '+sha(p) in log,p
for name,n in [('frames',2267),('ticks',223),('right',1440),('edge28',1440)]:
    assert len(rows('video/input/'+name+'.csv'))==n
assert len(rows('video/reference/angles.csv'))==1480
with tempfile.TemporaryDirectory() as tmp:
    subprocess.run([sys.executable,'-B','spectrum.py',tmp],check=True)
    for p in Path('results').glob('*.csv'):compare(p,Path(tmp)/p.name)
    assert len(list(Path(tmp).glob('*.csv')))==7
# All 14 windows and 8 observation choices. Reconstruct the norm from relative angle.
a=rows('video/reference/probe28_angles.csv')
assert len(a)==112
def key(x):return x['signal'],x['roi'],int(float(x['end_s']))
assert len(set(map(key,a)))==112
for p,q in zip(sorted(a,key=key),sorted(result('bounds'),key=key),strict=True):
    assert all(p[k]==q[k] for k in ('signal','roi')) and close(p['end_s'],q['end_s'])
    r=20*float(q['R20'])
    w=math.sqrt(r*r+1+2*r*math.cos(math.radians(float(p['phase_deg']))))
    assert close(w/21,q['R21']) and close((w+11)/32,q['R32_max'])
env=result('envelope')
assert len(env)==14
assert [int(float(x['end_s'])) for x in env if float(x['minR20'])>.95>float(x['upperR32'])]==list(range(102,127,3))
for method in ['ticks','state']:
    a=[x for x in result('minima') if x['case']=='extended' and x['method']==method]
    assert [(int(x['cycle']),int(x['largest_m'])) for x in a]==[(42,7),(109,6),(185,5),(253,2)]
    b=[x for x in result('drift') if x['case']=='extended' and x['method']==method]
    assert len(b)==6 and all(int(x['positive' if int(x['id'])<3 else 'negative'])==314 for x in b)
x=next(x for x in result('minima') if x['case']=='physical' and x['method']=='ticks')
assert x['cycle']=='42' and close(x['R7'],.8893145751)
# Independent use of published mechanical constants. The two escapement endpoints differ.
d=np.load('m1/stock00.npz')
M=.12+7*(.13+.019+.0086)
J=.019*.025**2+.0086*.027**2
b=.0086*.027-.019*.025
assert np.allclose(d['p'][:2],[M,M*9.81/.35],atol=1e-12,rtol=0)
code=Path('m1/flow.cpp').read_text()
for k,v in [('J',J),('b',b),('cm',2.4e-6),('tau',4.51e-5)]:
    assert close(re.search(r'\b'+k+r'=([-0-9.e]+)',code)[1],v,1e-14)
assert 'q*z-.273' in code
print('OK · 20 video tables and record, 112 readouts, 7 derived CSV, two M1 phase definitions, mechanical constants')

"""Fast independent consistency checks on frozen data. Run without -O."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path
import os,csv,math
os.chdir(Path(__file__).resolve().parent)
assert __debug__
def read(f):return list(csv.DictReader(open(f)))
for x in Path('inputs').iterdir():
    p=Path('ring/source' if x.suffix=='.py' else 'operator/inputs')/x.name
    assert x.read_bytes()==p.read_bytes()
a=read('local/results/full.csv')
assert len(a)==2450 and Counter(r['c_first']for r in a)=={'7':1112,'8':664,'':674}
assert all(all(F(r['c'+str(k)])==0 for k in range(7))for r in a)
l={(r['start'],r['lower'],r['raise']):r for r in a}
assert len(l)==2450
checks=Counter()
for r in read('operator/results/six_site.csv'):
    if r['input']=='mix' or r['enabled']!='TG+-N':continue
    k=int(r['order']);val=F(l[r['input'],'246','357'][dict(raw='m',connected='c')[r['observable']]+str(k)])
    assert r['unit']==('i' if k%2 else '1')
    assert F(r['plus'])==val and F(r['minus'])==(-1)**k*val
    checks[r['input']]+=1
assert len(checks)==5 and set(checks.values())=={18}
print('Operator and local implementations match on',sum(checks.values()),'coefficients in both directions.')
k=read('local/results/series.csv')
assert Counter(r['leading_found']for r in k if r['obs']=='k6')=={'10':63,'12':119,'':63}
assert [r['t10']for r in k if (r['input'],r['sites'])==('246','234567')]==['-17/2']
dec={(r['lower'],r['raise']):F(r['weight']) for r in read('local/results/decoder.csv')}
s=defaultdict(F)
for (x,u,v),r in l.items():s[x]+=dec[u,v]*F(r['c7'])
assert len(s)==35 and set(s.values())=={1}
n=0
for row in read('local/results/independent_phases.csv'):
    x=row['input']
    def q(u,v):return [int(str(j)in u)-int(str(j)in v)for j in range(1,8)]
    def coef(u,v):return F(l[x,u,v]['c7'])if (x,u,v)in l else -F(l[x,v,u]['c7'])
    if row['components']:
        n+=1
        p=[w.split('-') for w in row['components'].split()]
        assert len(p)==7 and all(sum(z)==0 for z in zip(*(q(u,v)for u,v in p)))
        assert -math.prod(coef(u,v)for u,v in p)==F(row['imag49'])!=0
    else:
        m=int(row['mod']);d=list(map(int,row['angles'].split()))
        assert all(sum(a*b for a,b in zip(q(u,v),d))%m==m//2 for u,v in dec if coef(u,v))
assert n==14
for depth in (4,5,6):
    data={(r['input'],float(r['t'])):r for r in read(f'local/results/trajectory{depth}.csv')}
    assert len(data)==24*(5 if depth==6 else 35)
    for (x,t),r in data.items():
        b=data[x,-t]
        for f in ('N','ReC','ImC','Im23','Im_raw246357'):
            assert abs(float(r[f])-(-1 if f.startswith('Im')else 1)*float(b[f]))<1e-12
    if depth<6:
        rows=read(f'local/results/classify{depth}.csv')
        assert sum(abs(float(r['t']))<=.75 and r['n_both']=='35' for r in rows)==16
print('Exact linear readout, 14 phase products, 21 flips and both time trajectories OK.')
u=[r for r in read('full/results/commutator.csv')if r['order']=='7']
assert Counter(F(r['total'])/F(r['spin_transfer']) for r in u)=={F(1):40,F(7,6):12}
assert sum(F(r['actual'])for r in read('full/results/support_on_z.csv'))==F(11,560)
assert Counter(r['Hamming']for r in read('operator/results/support.csv')if F(r['W7_over_i']))=={'4':8}
first={('7BC','1'):1,('7BC','-1'):3,('46980','1'):2,('46980','-1'):3}
R=read('ring/results/moments.csv')
assert len(R)==4*257
for r in R:
    on=int(r['t'])>=first[r['pattern'],r['sign']]
    assert int(r['connected_6'])==64*on
    if on:assert any(int(r['nonuniform_'+str(i)])for i in range(1,6))
assert not any(int(r['nonuniform_snapshots'])for r in read('ring/results/controls.csv'))
assert [int(r['nonzero_K6'])for r in read('ring/results/clamp.csv')]==[64]+[0]*6
assert [int(r['n6'])for r in read('classic/results/differences.csv')]==[0,56,64,64,0,64,64,64]
assert [(F(r['K6']),F(r['K7_factor'])) for r in read('bridge/quadratures.csv')if r['pattern']=='7BC' and r['word']=='XYXYXY']==[(F(-304,3**12),F(208,3**13))]
print('Operator weights, classical and one-mode checks OK.')

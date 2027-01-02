"""One independent expansion of 24×8 markers and calibration checks."""
from pathlib import Path
from collections import Counter,defaultdict
import csv,math,json,sys
from detector import compose,observe
root=Path(__file__).resolve().parent
result=Path(sys.argv[1])
def read(f):
    with open(f,newline='') as x:return list(csv.DictReader(x))
def same(a,b,tol=1.e-10):
    assert math.isclose(a,b,abs_tol=tol,rel_tol=1.e-11),(a,b)
def key(r):
    return tuple(r[x] for x in ('word','sign','target','ref','channel'))
for name in ['contrast.csv','profiles.csv','rank.csv','profile_map.csv','pre_norm.csv','cuts.csv','yields.csv']:
    a=read(result/name);b=read(root/'results'/name)
    assert len(a)==len(b)
    for x,y in zip(a,b):
        assert x.keys()==y.keys()
        for k in x:
            if x[k]!=y[k]:
                assert k not in ('word','sign','target','ref','channel','mode','trace_id','x_changed','times_changed')
                same(float(x[k]),float(y[k]),1.e-5 if name=='contrast.csv' and k in ('D5','Yp','Li10','Neff','D5_L1600','D5_R3200') else 1.e-10)
j=json.loads((result/'summary.json').read_text())
assert j['base_series']==48 and j['max_mass']<1.e-8 and j['ledger_rows']==8704
assert j['max_grid_D5']<5e-5 and max(j['max_errors'].values())<2e-10
# Re-expand each active pulse using independent left/right contributions.
markers=read('data/markers.csv')
windows=defaultdict(list)
for r in markers:
    if int(r['loss']):windows[r['letters']].append(float(r['recordable_P']))
words=dict(A='111111221212222222112121',B='111112111121222221222212')
times=defaultdict(Counter)
for r in read(result/'cuts.csv'):
    i=int(r['cut']);p=float(r['x']);w=words[r['word']]*2
    slot=windows[w[i:i+4]]
    assert len(slot)==int(r['n'])
    for t in slot:
        times[key(r)][t]+=(1-p)*int(r['E_release'])+p*int(r['E_next'])
meta={key(r)+(r['mode'],):r for r in read(result/'profiles.csv')}
assert len(meta)==128
counts=Counter()
for r in read(result/'ledger.csv'):
    k=key(r);m=r['mode'];record=meta[k+(m,)]
    t=float(r['time']);counts[k,m,t]+=1
    same(float(r['u_raw']),times[k][t])
    same(float(r['total_raw']),math.fsum(times[k].values()))
    same(float(r['b_raw']),times[k][t]/4608)
    same(float(r['factor']),float(record['factor']))
    same(float(r['b']),float(r['factor'])*times[k][t]/4608)
    if m=='raw':same(float(r['factor']),1.)
assert counts==Counter((k[:-1],k[-1],t) for k in meta for t in times[k[:-1]])
# Negative controls. An unchanged release cannot respond to arbitrary x.
x=[i/24 for i in range(24)]
s=compose('A',1,[1]*24,x,[[t]*8 for t in range(1,25)])
assert s.u==(8.,)*24 and s.total==192
s.normalize('common');assert s.total==192 and s.u==(8.,)*24
for f in (lambda:compose('B',1,[1]*24,[1.001]*24,[[1]*8]*24),
          lambda:compose('B',-1,[1]*24,x,[[None]*8]*24),
          lambda:observe([(0,2,1,24)]*9,[(0,0,0,24)]*9,1,12,'drive')):
    try:f()
    except ValueError:pass
    else:raise AssertionError('failed guard')
print('R131 detector checks passed')

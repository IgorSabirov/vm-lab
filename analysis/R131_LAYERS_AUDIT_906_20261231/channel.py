"""Reaggregate archived R131 outputs, without changing any nuclear parameter."""
import csv,sys,statistics
from pathlib import Path
src=Path(sys.argv[1]).parent/'R131_HYBRID_CHANNEL_906_20261231'/'results'/'conditional'
def rows(name):
    with (src/name).open() as f:yield from csv.DictReader(f)
data=[r for r in rows('conditional.csv') if r['window']=='cycle' and r['scale_mode']=='fixed_341']
assert len(data)==48
vals={(int(r['alignment']),int(r['W_changed'])):float(r['D5']) for r in data}
a,b=([vals[i,k] for i in range(24)] for k in [0,1])
print('means',statistics.mean(a),statistics.mean(b),'correlation',statistics.correlation(a,b))
for v in [a,b]:
    assert [i for i in range(24) if v[i]>0]==[8,9]
    print('min max mean of negatives',min(v),max(v),statistics.mean(t for t in v if t<0))
for r in rows('pass.csv'):
    if r['window']=='cycle' and r['W_changed']=='0':
        if r['signal']=='profile':assert int(r['all'])==5024
        if r['signal']=='dose':assert (int(r['all']),int(r['some']),int(r['never']))==(2667,2357,0)
with (Path(sys.argv[2])/'alignments.csv').open('w',newline='') as f:
    z=csv.writer(f,lineterminator='\n');z.writerow(['phase','D5_same_W','D5_changed_W','changed_minus_same'])
    for j in range(24):z.writerow([j,a[j],b[j],b[j]-a[j]])

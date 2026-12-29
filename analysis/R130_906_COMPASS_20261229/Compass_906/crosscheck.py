"""Trace the primary numerical statements of the report back to output tables."""
from pathlib import Path
import csv,json
from fractions import Fraction as Q
if not __debug__: raise RuntimeError
def rows(p):return list(csv.DictReader(open(p)))
def read(p):return json.load(open(p))
def m(n):
    if n<7:return [2,4,4,8,7,12][n-1]
    k=n//2
    return k*(k+1)-(n%2==0)
rays=rows('rays/data/scan.csv')
assert sum(int(v['all']) for v in rays[:6])==17895696
assert sum(int(v['mixed']) for v in rays[:4])==69228
assert sum(int(v['back_total']) for v in rays)==2526
for x in rows('prior/summary.csv'):
    y=rays[int(x['n'])-1]
    assert x['mixed']==y['mixed']
    if x['sign']=='1':
        assert x['largest_seen']==y['forward_max'] and x['unseen']=='0'
    else:
        assert x['largest_seen']==y['back_max'] and x['unseen']==y['back_total']
for x in rows('horizon/horizons.csv'):
    n=int(x['n'])
    assert max(int(x['branch_example']),int(x['branch_3_then_zeros']))<=m(n)
    if n>=7:assert int(x['branch_example'])==m(n)
    if n<=6:assert int(rays[n-1]['forward_max'])==m(n)
for x in rows('data/classification.csv'):
    n=int(x['n']);j=x['law']=='joint'
    if n==1:q=[0,0,2,7] if j else [0,0,8,1]
    elif n%2:q=[1,0,n+1,8*n-2] if j else [1,0,7*n+1,2*n-2]
    else:q=[n-1,6*n if j else 4*n,n-1,n+2 if j else 3*n+2]
    assert [int(x[t]) for t in ('ray','period','escape','bounded_aperiodic','open')]==q+[0]
for x in rows('data/one.csv'):
    if x['class']=='period':
        assert int(x['step_or_period'])==4*int(x['n'])
        assert (x['Re'],x['Im'])==('1','0')
for r in rows('cycle/data/sum.csv'):
    assert Q(r['full'])-Q(r['dephase_all'])==Q(r['shift_all'])
assert read('lemma/result.json')['local']['minus']['K_times4']==[[[0,0],[0,2],[2,0]],[[-2,-2],[0,0],[0,0]],[[0,0],[2,0],[0,2]]]
x=read('data/native.json')
assert all(v=={'16':'9/16','17':'3/8','18':'1/16'} for v in x['at4_lengths'].values())
assert x['at4_success_words'][:3]==['040820005040820005','040820004040820005','040820005040820004']
assert read('data/replica.json')==[[4,16,4,16,16,16,4,16,4]]*4
print('Horizon, counts, periods, signs, interference and conditional length channel agree.')


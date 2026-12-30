import csv,json,sys,zipfile
from fractions import Fraction as F
from pathlib import Path
R=Path(__file__).resolve().parents[1];out=Path(sys.argv[1])
plan=json.loads((R/'plan.json').read_text()); fore=json.loads((R/'forecasts.json').read_text())
rows=[]
def add(src,c,expected):
    actual=F(c['kappa']); expected=F(expected)
    s,m=(sum(c['counts'][:2]),sum(c['counts'][2:])) if 'counts' in c else (None,None)
    status='match' if actual==expected else 'refuted'
    rows.append((src,c['word'],c['sign'],expected,actual,abs(expected-actual),abs(expected-actual)/expected if expected else None,0,status,s,m,c.get('passages_per_pair'),c.get('duration_slope'),c.get('bounded_period')))
def loads(f):return json.loads((out/f).read_text())
with zipfile.ZipFile(R/'inputs/PairClock_906.zip') as archive:
    baseline=json.loads(archive.read('PairClock_906/data/certificates.json'))
for r in baseline:
    c=loads('cert/%s_%s.json'%(r['word'],r['sign']));add('PairClock',c,r['kappa'])
for w,pred,kind in [(w,plan['prediction'],'primary' if w==plan['primary'] else 'odd_grid')for w in plan['secondary']]+[(w,k,'cover') for w,k in plan['deduced_control'].items()]+[('3000000300000000',['4','8'],'additional'),('0103',['0','0'],'periodic'),('2033',['18/7','16/19'],'ClockAudit')]:
    for s,k in zip([1,-1],pred):add(kind,loads(f'cert/{w}_{s}.json'),k)
for label in ['length100','odd','even']:
    for s,k in zip([1,-1],fore[label]['k']):add('forecast_'+label,loads(f'holdout/{label}_{s}.json'),k)
for m in range(11):
    for s,k in zip([1,-1],['4/31','45/17' if m else '36/13']):add('even_exploratory_vs_theorem',loads(f'even/{m}_{s}.json'),k)
assert [(r[0],r[2])for r in rows if r[8]!='match']==[('additional',-1)]
with (out/'comparison.csv').open('w')as f:
    tab=csv.writer(f);tab.writerow('test word sign reference_kappa actual_kappa abs_error rel_error tolerance outcome S M h d period'.split());tab.writerows(rows)

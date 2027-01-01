"""Recompute the finite empirical bounds and errors without running dynamics."""
from pathlib import Path
import numpy as np, csv,json,hashlib
from collections import defaultdict
root=Path(__file__).resolve().parents[1]
def rows(p):
    with open(root/'results'/p) as f:return list(csv.DictReader(f))
def same(a,b):np.testing.assert_allclose(float(a),float(b),rtol=1.e-10,atol=1.e-8)
for path in ('freeze/locked.sha256','refined/freeze/locked.sha256'):
    for line in (root/path).read_text().splitlines():
        hexd,name=line.split()
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==hexd
for s in ('test','transfer'):
    t=np.load(root/'results'/f'guard_A_{s}_predictions.npz')
    r=np.load(root/'guard/data'/f'old_A_{s}_250.npz')
    np.testing.assert_array_equal(t['target'],np.diff(r['events'][0,:,0,:25],axis=1))
    for row in rows('guard_A.csv'):
        if row['split']==s:
            err=1e6*(t[row['model']]-t['target'])
            same(row['rms_us'],np.sqrt((err**2).mean()))
            same(row['mae_us'],np.mean(abs(err)))
    assert np.max(abs(t['k16']-t['Pv']))<1e-12
data=rows('guard_predictions.csv')
for line in rows('guard_B.csv'):
    chosen=[r for r in data if all(r[k]==line[k] for k in ('batch','family','mode','target'))]
    assert len(chosen)==96
    groups=defaultdict(list);err=[]
    for r in chosen:
        groups[r['journal']].append(float(r['actual_s']))
        err.append((float(r['actual_s'])-float(r['pred_s']))*1e9)
    same(line['rmse_ns'],np.sqrt(np.mean(np.square(err))))
    same(line['max_abs_ns'],np.max(np.abs(err)))
    same(line['oracle_min_max_ns'],max(np.ptp(x) for x in groups.values())*.5e9)
    same(line['oracle_min_rms_ns'],np.sqrt(sum(len(x)*np.var(x) for x in groups.values())/len(err))*1e9)
print('Both locks, all verified A predictions and all B scores and fixed-action bounds agree.')

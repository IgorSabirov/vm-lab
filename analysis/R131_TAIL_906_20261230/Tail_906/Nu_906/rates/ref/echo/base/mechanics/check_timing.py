"""Verify all cut orientations, release weights, and two-level differences."""
from pathlib import Path
from collections import defaultdict
import csv
import json
from hashlib import sha256
from statistics import fmean
ROOT=Path(__file__).parent
CSV=ROOT/'analysis/METRONOME_INVERSE_DEFECT_20261209/moving_base/bh1_sequence/output/cuts.csv'
def rows(p):
    return list(csv.DictReader(p.open()))
assert sha256(CSV.read_bytes()).hexdigest()=='e9b1e8ec6502f1b43cd2e86ee0ca0fc26da9c6e333aafadb1f3645aa97eac62a'
assert sha256((ROOT/'paired_cuts.csv').read_bytes()).hexdigest()=='8bf8b76930f958c688a75eaf501bb1864f1825d5f83a6c7ff939a4b657b07ff4'
ref={(r['word'],r['cut'],r['j']):(r['input'],int(r['output'][-1])) for r in rows(CSV) if r['readout']=='final_settled'}
assert len(ref)==384
escape=json.loads((ROOT/'escape.json').read_text())
for r in rows(ROOT/'paired_cuts.csv'):
    v=escape['words'][r['word']]
    i=int(r['cut'])
    assert len(v)==24 and (v+v)[i:i+4]==r['first_four']
    e=next(u for u in escape['runs'][r['word']] if u['first_site']==i)
    assert int(r['escaped_bits'])==e['escaped']==len(e['left_steps'])+len(e['right_steps'])
summary=json.loads((ROOT/'timing/summary.json').read_text())
previous=None
for h in ('0.025','0.0125','0.00625'):
    markers=rows(ROOT/'timing'/f'markers_{h}.csv')
    full=rows(ROOT/'timing'/f'expanded_{h}.csv')
    assert len(markers)==128 and len(full)==384
    assert sum(int(r['loss']) for r in markers)==82
    assert all(r['changes']==r['loss'] for r in markers)
    assert {(r['word'],r['cut'],r['j']):(r['letters'],int(r['loss'])) for r in full}==ref
    for name,want in [('A',385),('B',341)]:
        a=[r for r in full if r['word']==name and int(r['loss'])]
        assert len(a)==dict(A=120,B=102)[name]
        t=[float(r['first_W_P']) for r in a for _ in range(int(r['escaped_bits']))]
        assert len(t)==want
        assert all(float(r['first_W_P'])<=float(r['recordable_P']) for r in a)
        assert abs(fmean(t)-summary[h][name]['weighted_mean_P'])<1e-10
        print(h,name,'weights',len(t),'mean',fmean(t))
    new={(r['letters'],int(r['j'])):float(r['first_W_P']) for r in markers if r['loss']=='1'}
    if previous:
        assert set(previous)==set(new)
        print('max abs change of 82 first-crossing times, in P',max(abs(previous[i]-new[i])for i in new))
    previous=new
print('All markers and signed histories verified.')

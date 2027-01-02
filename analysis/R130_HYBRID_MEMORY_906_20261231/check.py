"""Integrity of the two target sections. Run once before replay, then on regenerated tables."""
import csv,math,json,sys,hashlib
from pathlib import Path
src=Path(__file__).resolve().parent
def read(p):
    with open(p) as f:return list(csv.DictReader(f))
def data(p):return json.loads(Path(p).read_text())
def rows(p):return read(src/p)
def fingerprint(path):return hashlib.sha256(path.read_bytes()).hexdigest()
parent=src.parent/'R130_NATIVE_VACUUM_BEATS_906_20261230'/'Native_906'/'source'/'Hybrid_906.py'
assert fingerprint(parent)=='9c553f579857d8e337aedd0dc558772368340dc582262024275aa246aa0cda51'
assert len(rows('JointWrites_906/inputs/G3.csv'))==1653
assert len(set(r['start'] for r in rows('JointWrites_906/inputs/G3.csv')))==1653
assert data(src/'JointWrites_906/tests/summary.json')['actual-1']['reachable']==29126
g=rows('results/gates_split.csv')
assert g==rows('results/gates.csv')
assert sum(int(r['count']) for r in g if int(r['differs_in_steps_2_9']))==371
assert sum(int(r['count']) for r in g if int(r['differs_in_72']))==9972
assert data(src/'readout/layer.json')['agreement_under_reference_stabilizer']==1728
assert data(src/'readout/quantum.json')['preI']==2508
for s in ('-1','1'):
    v=data(src/'feedback/expected.json')[s]['main']
    assert v['restore']==v['clock']=={'1':9972}
    assert data(src/'feedback/four/expected.json')[s]['status']=={'same':9972}
if len(sys.argv)>1:
    ref=Path(sys.argv[1])/'results'
    for name in ref.glob('*.csv'):
        a=read(name);b=rows('results/'+name.name)
        assert len(a)==len(b) and a and b
        for u,v in zip(a,b,strict=True):
            assert u.keys()==v.keys()
            for k,x in u.items():
                if x!=v[k]:
                    assert k.startswith('alpha') and math.isclose(float(x),float(v[k]),abs_tol=1.e-10,rel_tol=1.e-12),(name,k,x,v[k])
    a=data(ref/'journal.json');b=data(src/'results/journal.json')
    assert a.keys()==b.keys()
    for k in a:assert abs(a[k]-b[k])<=1.e-10
    for name,n in [('projection.csv',9972),('control/recovery.csv',19944),('control/four.csv',19944)]:
        assert len(rows('build/'+name))==n
print('R130 checks passed')

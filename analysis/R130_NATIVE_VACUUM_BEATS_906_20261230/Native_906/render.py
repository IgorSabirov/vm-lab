"""Build the self-contained Russian report, embedding only measured trajectories."""
from pathlib import Path
import csv,sys,json,collections
root=Path(__file__).resolve().parent
def read(file):
    with (root/'results'/(file+'.csv')).open() as stream:return list(csv.DictReader(stream))
def key(x):return tuple(x[k]for k in ('sign','w','A','B'))
runs={key(r):dict(r,steps=[]) for r in read('matched') if r['d']=='2'}
for row in read('paths49'):
    k=key(row)
    for col in ('sign','w','A','B'):row.pop(col)
    runs[k]['steps'].append(row)
assert len(runs)==32
for r in runs.values():
    assert len(r['steps'])==(25 if r['sign']=='1' else 22)
    assert r['first_use']==str(int(r['sign'])*7)
assert all(int(r['events'])==5221291 for r in read('summary'))
out=Path(sys.argv[1]) if len(sys.argv)>1 else root/'REPORT.html'
out.write_text((root/'base.html.in').read_text().replace('@@DATA@@',json.dumps(list(runs.values()),separators=(',',':'))))

"""Partition the measured inter-group impulse by pre-impact separation."""
from pathlib import Path
import csv,json,numpy as np
root=Path(__file__).resolve().parents[1]
def table():
    for f in sorted((root/'flux').rglob('*_pairs.csv')):
        tag=f.name[:-10]
        with np.load(root/'starts'/(tag.split('_')[0]+'.npz'))as z:x=z['x']
        with f.open()as data:rows=list(csv.DictReader(data))
        p,m=[np.array([int(row[q]) for row in rows])for q in ('p','m')]
        d=np.linalg.norm(x[p]-x[m],axis=1)
        s=next(a for a in json.loads((f.parent/'summary.json').read_text())if a['tag']==tag)
        j=np.array([float(row['J'])for row in rows])
        assert abs(sum(j)-s['J'])<1e-8 and len(j)==s['distinct_pairs'] and sum(d<=2.30)==s['pairs0']
        yield dict(tag=tag,initial=int(sum(d<=2.30)),later=int(sum(d>2.30)),J_short=j[d<=1.35].sum(),J_long=j[(d>1.35)&(d<=2.30)].sum(),J_new=j[d>2.30].sum(),J_total=j.sum())
if __name__=='__main__':
    r=list(table())
    assert len(r)==5
    with (root/'tables'/'contacts.csv').open('w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)

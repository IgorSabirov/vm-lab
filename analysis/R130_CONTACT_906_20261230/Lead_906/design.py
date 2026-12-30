"""Deterministic study design. No access to velocity histories."""
import csv,sys,itertools as it,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'prior'))
import rings,dense
dense.law='G'
PAIRS=[(168,171),(91,102),(106,107),(0,1)]
def make(mask):
    A,B=iter('145'),iter('28A')
    return '0'+''.join(next(A if j in mask else B)for j in range(6))
NEW=tuple(map(make,it.combinations(range(6),3)))
OLD=('7BC','46980')
assert len(set(NEW))==20 and NEW[0]=='014528A'
def words(seed):
    assert seed in range(90600,90604)
    return OLD if seed<90602 else NEW
def read(p):
    with Path(p).open()as f:return list(csv.DictReader(f))
def save(p,cols,rows):
    p=Path(p);p.parent.mkdir(exist_ok=True,parents=True)
    with p.open('w')as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(cols.split());w.writerows(rows)
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def preflight():
    assert digest(ROOT/'DESIGN.sha256')=='91e29ee59d2c1414621b4162968c6686e00edccc0b68a1397433712a5115d2df'
    for r in (ROOT/'DESIGN.sha256').read_text().splitlines():
        h,f=r.split();assert digest(ROOT/f)==h,f
def lock():
    preflight()
    for row in (ROOT/'FROZEN.sha256').read_text().splitlines():
        h,f=row.split();assert digest(ROOT/f)==h,f

import json,csv
from pathlib import Path
p=Path(__file__).resolve().parent
def read(name):
    with (p/name).open() as f:return list(csv.DictReader(f))
a=read('rhythm_cross/comparison.csv')
assert len(a)==128 and sum(int(q['slice_pairs']) for q in a)==2829056
assert sum(int(q['odd_shift'])for q in a)==1414528
d={}
for r in read('data/labels.csv'):
    key=r['n'];k=r['family'];t=d.setdefault(key,{}).setdefault(k,[None,None,r['type'],int(r['period'])])
    assert t[2:]==[r['type'],int(r['period'])]
    t[int(r['sign'])<0]=int(r['first_signed'])
assert len(d)==128
for n,row in d.items():
    for k,t in row.items():
        assert None not in t
        if k in ('M1','M2'):assert t[:2]==[0,0]
        elif k in ('M3','P12') or (n=='2' and k=='P21'):
            assert t[3]==(3*int(n) if int(n)%2==0 else 0)
        else:assert t[3]==(3*(int(n)+1) if int(n)%2 else 0)
tpl=(p/'base.html.in').read_text()
(p/'REPORT.html').write_text(tpl.replace('@@DATA@@',json.dumps(d,separators=(',',':'))))

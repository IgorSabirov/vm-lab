import csv,json,sys,itertools
from pathlib import Path
out=Path(sys.argv[1])
author=json.loads((out/'dyer.stdout').read_text())
def runs(file,mode):
    d=json.loads((Path('inputs/dyer/mode_content_files')/file).read_text())
    times=d['times']
    assert len(times)==len(d['modes'])
    assert times==list(range(-10,61)), (file,times)
    indices=[int(t) for t,m in zip(times,d['modes'],strict=True) if mode in m]
    segments=[]
    for _,items in itertools.groupby(enumerate(indices),key=lambda p:p[1]-p[0]):
        seq=[t for _,t in items]
        segments.append([seq[0],seq[-1]])
    return segments
def windows(r):
    return ' | '.join(f'[{a},{b}]' for a,b in r)
with (out/'comparison.csv').open('w') as f:
    w=csv.writer(f)
    w.writerow(['id','units','S1','star','author_exits','direct_intervals_inclusive','last_minus_table','abs_error_last','rel_error_last','status','table_equals_exit','active_at_5'])
    for row in csv.DictReader(open('inputs/s1.csv')):
        k=row['id']
        r=runs(f'dw_{k}_with_dw.json',[2,2,'DW'])
        exits=[b for a,b in r if b<60]
        assert exits==author[k]
        target=int(row['tmax'])
        delta=r[-1][-1]-target
        status='ambiguous' if int(row['ambiguous']) else ('exact_last' if not delta else 'different_last')
        vals=[k,'M',target,row['ambiguous'],str(exits),windows(r),delta,abs(delta),abs(delta)/target,status,target in exits,any(a<=5<=b for a,b in r)]
        print(*vals)
        w.writerow(vals)
neg=runs('dw_0004_no_dw.json',[2,2,'DW'])
assert not neg
pos=runs('dw_0010_33_with_dw.json',[3,3,'DW'])
assert pos
print('no DW 0004:',neg,'33 0010:',pos)
old=json.loads(Path('inputs/bh1/CHECKS.json').read_text())
new=json.loads((out/'CHECKS.json').read_text())
assert new['identities']==old['identities'] and all(s=='0' for s in new['identities'].values())
assert max(abs(new['coefficients'][k]-v) for k,v in old['coefficients'].items())<1e-14
print('Original BH1 symbolic identities:',len(new['identities']),'all match; reported coefficients',new['coefficients'])

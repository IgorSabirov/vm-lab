"""Validate the declared file ancestry, evidence and reference comparisons."""
import csv, json, hashlib, io,sys,zipfile,subprocess
from pathlib import Path
from fractions import Fraction
from rebuild import R,REPO,T,check,rows,links
p=R/T
def read(f):
    with f.open()as s:return list(csv.DictReader(s))
for r in rows:check((R/r['path']).read_bytes(),r)
subprocess.run([sys.executable,'-B','check_manifest.py','verify','.'],cwd=p,check=True)
assert len(rows)==187 and sum(x['stage']=='rebuild'for x in rows)==128
with zipfile.ZipFile(p/'inputs/PairClock_906.zip')as z:
    for r in links:
        b=z.read(r['local_member']) if r['local_member'].startswith('PairClock') else (R/r['local_member']).read_bytes()
        check(b,r)
        if '--upstream' in sys.argv:check((REPO/r['git_path']).read_bytes(),r)
    phase={(v['word'],v['sign']):v['kappa']for v in csv.DictReader(io.StringIO(z.read('PairClock_906/data/phase.csv').decode()))}
data=read(p/'runs/comparison.csv')
assert {(x['word'],x['sign']):x['actual_kappa']for x in data if x['test']=='PairClock'}==phase
assert len(phase)==14 and len(links)==20 and len(data)==70
assert [(x['word'],x['sign'],x['reference_kappa'],x['actual_kappa'])for x in data if x['outcome']=='refuted']==[('3000000300000000','-1','8','1/4')]
for x in data:
    if x['period']:
        assert x['period']=='20' and x['actual_kappa']=='0'
        continue
    g=int(x['S'])-int(x['M']);h=int(x['h'])
    assert int(x['d'])==g*h and Fraction(x['actual_kappa'])==Fraction(g,h)
    if x['word'].startswith('233') and set(x['word'][3:])<={'0'}:
        n=len(x['word'])-3
        expected=('18/7','21/20') if n%2 else ('4/31','45/17' if n else '36/13')
        assert x['actual_kappa']==expected[int(x['sign']=='-1')]
lens=read(p/'runs/lengths.csv')
assert all(r['reference']==r['obtained'] for r in lens)
assert sum(int(r['obtained'])for r in lens if r['test']=='event_stream')==63383
assert sum(r['test']=='forecast_u' for r in lens)==5
assert sum(r['test']=='PairClock_length'for r in lens)==294
assert len(read(p/'extras/cases.csv'))==35184
assert len(read(p/'runs/fits.csv'))==360
assert len(read(p/'two_threes/family.csv'))==63 and len(read(p/'two_threes/masks.csv'))==156
assert sum(r['word']=='all_22201' for r in read(p/'runs/focus.csv'))==2
print('20 ancestry links, 14 baseline branches, 70 comparison rows, 63,383 length changes, 35,184 Memory rows. OK')

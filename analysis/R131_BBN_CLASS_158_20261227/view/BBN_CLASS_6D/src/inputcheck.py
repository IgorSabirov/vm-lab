"""Verify the frozen source files and the exact #266 radiation jump for both words."""
from pathlib import Path
import csv,sys,hashlib,json
from fractions import Fraction
root=Path(__file__).resolve().parents[1]
def read(p):return json.loads(p.read_text())
def csvs(p):return list(csv.DictReader(p.open()))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def git(p):
    x=p.read_bytes()
    return hashlib.sha1(b'blob %d\0'%len(x)+x).hexdigest()
s=read(root/'env/sources.json')
assert s['commit']=='2ea402694c23a040de0801bc74f0813b1710f2ec'
for item in s['inputs']+read(root/'env/jacobians.json'):
    path=item['path']
    if path.startswith('cmb_sixfit/results/') or path=='cmb_sixfit/model.py':
        p=root/('src' if path.endswith('.py') else 'data')/Path(path).name
        if p.is_file():
            assert git(p)==item['sha'],path
            print('verified git blob',path,item['sha'])
t=read(root/'data/cuts.json')
assert t['number_of_cuts']==24
for lab,n in zip(('A','B'),(76,80)):
    assert sum(r['escaped'] for r in t['runs'][lab])==n
    row=next(r for r in csvs(root/'data/release.csv') if r['case']=='pulse_'+lab)
    R=Fraction(n,24*24)
    assert abs(float(row['rho_dr_plus_over_gamma'])-float(R))<1e-14
    print('R',lab,str(R))
rows=csvs(root/'data/bbn.csv')
assert len(rows)==36
for row in csvs(root/'data/bbn_input.csv'):
    knot=next(q for q in rows if q['case']==row['case'] and float(q['omega_b'])==.02242)
    assert knot['Yp']==row['LINX_Yp']
    j=read(root/'data'/(row['case']+'.json'))
    assert j['N_eff_rad']==float(row['N_eff']) and j['LINX']['Yp']==float(knot['Yp'])
    print(row['case'],row['N_eff'],row['LINX_Yp'])
for p in sorted((root/'data').glob('*')):
    print(sha(p),p.name,p.stat().st_size)

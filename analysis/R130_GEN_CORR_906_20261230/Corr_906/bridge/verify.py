"""Check provenance and principal exact assertions on existing tables."""
from pathlib import Path
import os,hashlib,json,csv
from fractions import Fraction as F
os.chdir(Path(__file__).resolve().parent)
assert __debug__
for src in json.load(open('sources.json')).values():
    for item in src.get('files',{}).values():
        assert hashlib.sha256(Path(item['path']).read_bytes()).hexdigest()==item['sha256']
def table(t):
    with open(t+'.csv')as f:return list(csv.DictReader(f))
assert len(table('starts'))==729*2*5
assert len(table('local'))==32
a={(x['pattern'],int(x['k'])):x for x in table('audit')}
for tag,ct in [('7BC',40),('46980',0)]:
    assert int(a[tag,1]['n6'])==ct
    assert a[tag,-1]['TV']==a[tag,-1]['off_sq_ratio']=='0'
assert a['7BC',1]['off6_sq_ratio']==a['7BC',1]['imag6_sq_ratio']=='1/729'
c={(x['pattern'],int(x['k']),int(x['mode_factorized']),int(x['n_ports'])):x for x in table('counts')}
for m in (0,1):
    assert c['7BC',1,m,6]['nonzero_connected']=='64'
    assert c['7BC',1,m,6]['nonzero_imag_connected']=='44'
    assert c['7BC',-1,m,6]['nonzero_connected']==c['46980',1,m,6]['nonzero_connected']=='0'
q=table('quadratures');assert len(q)==128
for x in q:
    if x['pattern']=='46980':assert F(x['K6'])==F(x['K7_factor'])==0
    if x['pattern']=='7BC' and x['word'] in ('XYXYXY','YXYXYX'):
        assert F(x['K6'])==-F(304,3**12) and F(x['K7_factor'])==F(208,3**13)
d={int(x['mask']):x for x in table('direct')}
assert d[63]['raw']=='0' and d[127]['raw']=='1/243'
assert d[63]['connected']=='-304/531441' and d[127]['connected']=='208/1594323'
print('bridge exact checks OK')

"""Read-only checks for the published statistics, without numerical libraries."""
import csv
from pathlib import Path
from statistics import mean

root=Path(__file__).resolve().parent/'data/tables'
def read(table):
    with (root/(table+'.csv')).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))

s=read('stats')
assert len(s)==len({r['tag'] for r in s})==144
d=[r for r in s if r['mode']=='raw']
assert len(d)==32
assert [sum(int(r[k]) for r in d)for k in ['fresh','only_new_fcc','strict_matches','strict_rotated_matches']]==[39565,2592,1520,11]
assert not any(int(r['exposed'])>1 for r in s if r['mode']=='empty')
for sign,expected in [('p',.842),('m',.705)]:
    assert round(mean(float(r['q_own']) for r in d if r['sign']==sign),3)==expected
q=read('break')
assert len(q)==16 and all(int(r['total'])==sum(int(r[k])for k in ('a','b','dust')) and float(r['min_sep'])>2.3 for r in q)
z=next(r for r in q if r['tag']=='p0m_vac')
assert [int(z[k])for k in ('total','a','b','dust')]==[1622,831,776,15]
q=read('interventions')
assert len(q)==32 and sum(float(r['S_correct'])>float(r['S_unturned']) for r in q)==31
assert [round(mean(float(r[k])for r in q),3)for k in ('S_correct','S_unturned','S_shuffled')]==[.813,-.183,.739]
g=read('relief')
assert len(g)==64
for cutoff,expected in [(0.9,(8,29)),(1.1,(3,25)),(1.35,(0,17)),(1.65,(0,5))]:
    pair=tuple(sum(float(r['gap'])>=cutoff for r in g if r['case'].startswith(stage)and not r['case'].endswith(('blank','perfect')))for stage in 'pd')
    assert pair==expected
z=read('pulse')
assert len(z)==328
a=[r for r in z if r['protocol']=='with'and r['plane']=='0']
assert len(a)==41 and [int(r['sided'])>0 for r in a]==[False]*6+[True]*35
assert float(a[6]['time'])==1.44 and int(a[-1]['cluster'])==9
assert all(int(r['sided'])==0 for r in z if r['protocol']=='without'or r['plane']!='0')
p=[r for r in read('plane_raw') if r['mode']=='raw'and r['plane']=='0']
for kind,totals in [('twin',[9,6,4]),('vac',[1,1,0])]:
    assert [sum(int(r[k])>=cut for r in p if r['kind']==kind) for k,cut in [('sided',1),('cluster',3),('allShell',3)]]==totals
c=[r for r in read('carrier')if r['kind']!='echo']
assert len(c)==32 and all(bool(int(r['daughter_new']))==bool(int(r['incoming']))for r in c)
b=read('newbath')
assert len(b)==32 and sum(r['hit']==r['predict']for r in b)==30
for pred,expected in [('1',[10,9,7,3]),('0',[22,1,1,0])]:
    sub=[r for r in b if r['predict']==pred]
    assert [len(sub)]+[sum(int(r[k])>=cut for r in sub)for k,cut in [('sided',1),('cluster',3),('allShell',3)]]==expected
points=[r for r in read('point')if not r['tag'].endswith('perfect')and r['intact']=='1'and r['atoms_in_045']=='0']
assert [sum(r['stage'].startswith(stage)for r in points)for stage in ('initial','parent','fracture','child')]==[48,16,1,1]
print('G1/G2 summary checks passed, including pulse, rotation, surface, ancestry and new-bath controls')

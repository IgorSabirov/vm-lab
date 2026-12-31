"""Read-only consistency checks. Standard library only."""
from pathlib import Path
import csv,collections
P=Path(__file__).resolve().parent
def rows(name):
 with (P/'out'/(name+'.csv')).open() as h:return list(csv.DictReader(h))
def key(r):return (r['tag'],r['c'],r['a'],r['b'])
def summary(g):return (len(g),len({r[:2] for r in g}),len({r[0] for r in g}))
def all_seen(records,mode):
 out=collections.defaultdict(list)
 for r in records:
    if r['mode']==mode:
        assert len(r['sequence'])==21 and r['sequence'].count('1')==int(r['seen'])
        out[key(r)].append(r['sequence'])
 assert all(len(a)==3 for a in out.values())
 return {k for k,e in out.items() if all('0' not in s for s in e)}
obs=rows('persistence')
assert len(obs)==240
keep=all_seen(obs,'removed')
complete=all_seen(obs,'full')
assert summary(keep)==(37,19,8)
assert summary(complete)==(40,21,9)
assert all(len({r['sequence'] for r in obs if key(r)==k and r['mode']=='removed'})==1 for k in complete)
print('Same triplet on every sampled frame, all 3 integration steps. Triplets/centers/branches')
print('Full',summary(complete),'core removed',summary(keep))
shell=rows('shells')
assert len(shell)==360
assert len({(r['tag'],r['id']) for r in shell})==56 and all(int(r['same12'])==21 for r in shell)
force=rows('force')
assert len(force)==56 and min(float(r['d']) for r in force)>2.3
assert all(int(r['bridges'])>0 and float(r['x4norm'])>1 and float(r['err_1e-06'])<1.e-6 for r in force)
assert sum(float(r['nn12_min'])>2.3 for r in force)==8
assert sum(float(r['inner12'])==0 for r in force)==8
en=rows('energy')
assert len(en)==54
for mode in ['removed','full']:
 print(mode,'max |dE|/N by step',[max(float(r['max_abs_dE_per_atom']) for r in en if r['mode']==mode and float(r['step'])==dt) for dt in [.004,.002,.001]])
z=rows('targets');counts=rows('counts')
assert len(counts)==128
assert {key(r) for r in z if int(r['deep'])}==complete
assert all(int(r['old_in_stencil'])==0 for r in z)
for cut in [1.4,2.3]:
 u=[r for r in z if float(r['d'])>cut]
 for row in counts:
    if float(row['cut'])!=cut:continue
    block=[r for r in u if r['tag']==row['tag']]
    assert len(block)==int(row['targets'])
    assert len({r['c'] for r in block})==int(row['centers'])
    for col in ['registered','swapped','linked']:
        assert len({r['c'] for r in block if int(r[col])})==int(row[col])
 assert summary({key(r) for r in u})[1:]==((197,46) if cut==1.4 else (21,9))
 print('G3 -> G4',cut,'all',summary({key(r) for r in u}))
 for col in ['registered','swapped','linked']:
    group={key(r) for r in u if int(r[col])}
    print(col,summary(group))
    if cut==2.3 and col=='linked':print('linked & persisted',summary(group&keep))
 if cut==2.3:print('whole new stencil outside old interaction radius',summary({key(r) for r in u if float(r['stencil_distance'])>2.3}))
for r in z:
 if r['linked']=='1':
    assert int(r['registered']) and len(r['route'].split())==int(r['edges'])+1
    assert float(r['max_angle'])<12 and float(r['max_height'])<.55
    last=r['route'].split()[-1].split('/')
    assert last[0]==r['c'] and set(last[1:])=={r['a'],r['b']}
if (P/'out/g5_counts.csv').exists():
 g=rows('g5_counts')
 for cut in [0,1.4,2.3]:
    u=[r for r in g if float(r['cut'])==cut and float(r['dt'])==.004]
    print('G4 -> G5',cut,'observations',len(u))
    for q in ['centers','forecast','inverted','registered','linked','linked_twice']:
        print(q,sum(int(r[q]) for r in u),sum(int(r[q])>0 for r in u))
    for r in u:
        assert int(r['linked_twice'])<=int(r['linked'])<=int(r['registered'])<=int(r['forecast'])<=int(r['centers'])
h=rows('g5_counts');trip=rows('g5_targets')
assert len(h)==66
for r in h:
 u=[q for q in trip if all(q[k]==r[k] for k in ['tag','sg','dt']) and float(q['d'])>float(r['cut'])]
 assert len(u)==int(r['fresh_triples']) and len(set(q['c'] for q in u))==int(r['centers'])
 for k in ['forecast','inverted','registered','linked','linked_twice']:
    assert len(set(q['c'] for q in u if int(q[k])))==int(r[k])
base=[r for r in h if float(r['cut'])==0 and float(r['dt'])==.004]
assert len(base)==18 and [sum(int(r[q]) for r in base) for q in ('centers','forecast','inverted','registered','linked','linked_twice')]==[231,15,0,8,8,5]
for sign,expected in [('1',[1,10,9]),('-1',[4,0,0])]:
 found=[]
 for dt in (.004,.002,.001):
    found.append({r['c'] for r in trip if r['tag']=='1p110' and r['sg']==sign and float(r['dt'])==dt and int(r['linked_twice'])})
 assert list(map(len,found))==expected and not set.intersection(*found)
for stage,cut,N,global_count,root_count in [('G4',1.4,124,116,65),('G4',2.3,12,12,8),('G5',0.,8,1,3)]:
 u=[r for r in rows('phase') if r['stage']==stage and float(r['cut'])==cut and r['dt'] in ('','0.004')]
 assert len(u)==3*N and len({(r['tag'],r['sg'],r['root']) for r in u})==root_count
 assert all(int(r['shared12'])==12 for r in u)
 assert [sum(int(r['A_first']) for r in u if r['method']==q) for q in ['before','after','local12']]==[global_count,N,N]
if (P/'out/patch_counts.csv').exists():
 p=rows('patch_counts');z=rows('patch_targets')
 assert len(p)==3*len(list((P/'patch').glob('*.npz')))
 assert len([q for q in p if q['dt']=='0.004'])==30
 for t in p:
    q=[r for r in z if all(r[k]==t[k] for k in ('radius','sign','dt')) and float(r['d'])>float(t['cut'])]
    assert len(q)==int(t['n']) and len({v['c'] for v in q})==int(t['centers'])
    for col in ['forecast','inverted','all','from_deep','exact','local']:
        assert len({r['c'] for r in q if int(r[col])})==int(t[col])
 assert all(not int(r['old_in_stencil']) for r in z if float(r['d'])>1.4)
from xml.etree import ElementTree
for filename in ['route.svg','route5.svg']:ElementTree.parse(P/'out'/filename)
assert len(rows('double_routes'))==36
for stage,final_id in [('G4',1260),('G5',1341)]:
 v=[r for r in rows('double_routes') if r['stage']==stage and r['mode']=='local']
 assert len(v)==6 and int(v[-1]['c'])==final_id
 assert float(v[-1]['min_to_old'])>2.30 and int(v[-1]['A_first'])==1
 assert max(float(r['max_step']) for r in v)<1.35
assert [int(r['local']) for r in rows('patch_counts') if r['dt']=='0.004' and r['radius']=='8.1' and r['sign']=='-1']==[21,7,3]
if (P/'out/release5.csv').exists():
 t=rows('release5')
 assert len(t)==24 and all(len(r['sequence'])==21 for r in t)
 assert all(int(r['n'])==(1361 if r['mode']=='removed' else 1672) for r in t)
print('Checks passed.')

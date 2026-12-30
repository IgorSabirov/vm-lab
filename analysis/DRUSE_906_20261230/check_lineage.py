"""Test lineage directly in reconstructed files. No simulation or network access."""
import csv, hashlib, json, sys
from pathlib import Path
from materialize import spec

base=Path(__file__).resolve().parent
def rows(p):
 with p.open(encoding='utf-8',newline='')as f:return list(csv.DictReader(f))
def check(arrays=True):
 if not __debug__:raise RuntimeError('Assertions required')
 d=json.loads((base/'lineage.json').read_text())
 A,B,C=[base/p for p in d['packages']]
 g=B/'g3'
 refs=spec()
 extra=d['addendum']
 additional={line.split('\t')[-1]for line in (base/extra['supplement']).read_text().splitlines()}
 assert sum(refs[k][2]for k in additional)==extra['extra_bytes']
 assert additional=={extra['package']+'/g3/cold/'+t+'.npz'for t in extra['cases']}
 assert {r['tag']for r in rows(base/extra['rows'])}==set(extra['cases'])
 for r in rows(base/extra['rows']):
  assert int(r['n'])==173 and int(r['retained'])==0 and float(r['break_rms'])>.35 and float(r['rms'])>.35
 refs={k:v for k,v in refs.items()if k not in additional}
 for package,r in d['packages'].items():
  sub=[v for k,v in refs.items() if k.startswith(package+'/')]
  assert len(sub)==r['arrays']+1 and sum(x[2]for x in sub)==r['bytes_with_html']
 for e in d['edges']:
  assert e['from'] in d['packages'] and e['to'] in d['packages']
  assert all((base/p).is_file() for p in e['evidence'])
 assert sorted((x['from'],x['to'])for x in d['edges']if x['type']=='state')==[(A.name,C.name),(A.name,B.name)]
 for name in ['engine.py','grains.py']:
  assert len({(p/'code'/name).read_bytes() for p in (A,B/'du',C)})==1
 for name in ['WHEELS.sha256','requirements.txt']:
  assert len({(p/name).read_bytes()for p in (base,A,B,C)})==1
 v=d['v0m']
 br=next(r for r in rows(A/'data/tables/break.csv') if r['tag']=='p0m_vac')
 assert [int(br[k])for k in ['total','a','b','dust']]==[v['parent'],*v['fragments'],v['debris']]
 pulse=rows(A/'data/tables/pulse.csv')
 hits=[r for r in pulse if int(r['sided'])]
 assert all(r['protocol']=='with'and r['plane']=='0'for r in hits)
 assert len(hits)==35 and float(hits[0]['time'])==1.44
 assert list(map(int,hits[-1]['ids'].split()))==v['old_centers']
 chips={r['tag']:r for r in rows(g/'data/chips.csv')}
 trials=rows(g/'data/trials.csv')
 assert len(trials)==56 and len(rows(g/'data/all_breaks.csv'))==112
 for keys,field in [(range(4),'primary_positive'),(range(10,14),'extra_positive')]:
  cases=[r for r in trials if r['tag'].startswith('raw-042-010-') and r['key']in set(map(str,keys))]
  assert len(cases)==8 and sum(int(r['positive'])for r in cases)==v[field]
 for s in 'pm':
  t='raw-042-010-'+s
  assert [int(chips[t][k])for k in ('seed','g1','g2')]==v['g3_seed_counts_by_birth'][s]
  assert int(chips[t]['orig9'])==0
  t2=next(r for r in trials if r['tag']==t and r['key']=='2')
  assert [int(t2[k])for k in ('linkcluster','deepcluster')]==v['bath2_linked_deep'][s]
 c=d['cycle'];paths=rows(C/'tables/robust_paths.csv')
 assert len(paths)==c['paths'] and sorted(r['tag']for r in paths if r['S']=='+++')==c['monotonic_S']
 nodes=rows(C/'tables/main.csv')
 assert len(nodes)==c['nodes'] and sum(int(r['g'])>1 for r in nodes)==c['regrowth']
 for chain in c['reverse_chains']:
  assert chain in {r['tag']for r in paths}
  assert json.loads((C/'reverse'/chain[:2]/'summary.json').read_text())['checks']==992
 print('Lineage, common solver, incident centers, birth counts, outcomes and paths verified')
 if not arrays:return
 import numpy as np
 def load(p):return np.load(p,allow_pickle=False)
 # Reconstruct the denominator using the final 112 case maps, without using outcomes.
 parents={k:load(g/'data'/(k+'.npz'))['born']for k in ('raw','sister','rot')}
 eligible=set()
 for fcase in (g/'cases').glob('*-ids.npz'):
  tag=fcase.stem[:-4];ix=load(fcase)['ix'];born=parents[tag.split('-')[0]]
  if len(ix)>=100 and np.all(born[ix]==2):eligible.add(tag)
 old={r['tag']for r in rows(g/'data/cold.csv')}
 assert len(old)==extra['archived_cold_count']and len(eligible)==extra['eligible_cold_count']
 assert old<eligible and eligible-old==set(extra['cases'])
 print('Cold controls verified against all 112 case maps, 59 archived + 2 additional')
 states=A/'data/states'
 # Compare both endpoints of the compact parent records to all eleven bridge files.
 bridge=B/'du/data'
 files=list(bridge.rglob('*.npz'));assert len(files)==11
 for f in files:
  with load(f) as a,load(A/'data'/f.relative_to(bridge)) as b:
   assert set(a)==set(b)
   for key in a:
    x,y=a[key],b[key]
    if x.shape!=y.shape:
     assert key in ('x','v','j') and len(y)==2
     x=x[[0,-1]]
    assert np.array_equal(x,y), (f,key)
 ids=load(states/'p0m_vac-ids.npz');f=load(g/'ancestor/frames.npz')
 assert np.array_equal(ids['pid'][ids['i1']],f['parent'])
 assert sorted(f['parent'][f['first_centers']].tolist())==v['old_centers']
 raw=load(g/'data/raw.npz')
 n=int(load(states/'p0m_vac.npz')['old']);assert n==v['seed']
 assert len(f['raw_fresh'])==9 and len(f['raw_centers'])==50
 for s in 'pm':
  t='raw-042-010-'+s
  ix=load(g/'cases'/(t+'-ids.npz'))['ix'];sel=raw['sel'][ix]
  origin=raw['origin'][ix]
  assert not set(origin).intersection(v['old_centers'])
  assert [(0<=origin).sum()-(origin>=n).sum(),(origin>=n).sum(),(origin<0).sum()]==v['g3_seed_counts_by_birth'][s]
  assert len(set(sel)&set(f['raw_centers']))==15 and len(set(sel)&set(f['raw_fresh']))==7
  row=next(r for r in rows(g/'data/G2G3.csv') if r['tag']==t and r['key']=='2')
  assert sorted(sel[list(map(int,row['retained'].split()))].tolist())==v['g2_centers']
  assert set(v['g2_centers'])<=set(f['raw_fresh'])
 for k in range(4):
  name=f'p{k}m_vac.npz'
  assert (C/'input'/name).read_bytes()==(states/name).read_bytes()
  with load(states/name) as p:
   for s,sign in [('p',1),('m',-1)]:
    with load(C/f'data/{k}{s}/run.npz') as q:
     for key,fac in [('x',1),('v',sign)]:assert np.array_equal(q[key],fac*p[key][-1,q['keep']])
 with load(C/'data/0p/run.npz') as x,load(states/'p0m_vac-break.npz')as y:
  for k in ['x','v']:assert np.array_equal(x['b'+k],y[k][-1])
 print('11 G3 bridge files, both shards, 4 G1 roots, 8 signed inputs and 0p fracture verified')
if __name__=='__main__':check('--tables' not in sys.argv)

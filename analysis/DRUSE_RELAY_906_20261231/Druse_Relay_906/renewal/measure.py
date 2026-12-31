import sys
from pathlib import Path
import numpy as np
import hashlib,csv
from layers import *
sys.path.insert(0,'lib')
from grains import _local
from defects import bridges,centers
jobs=[(s,str(k)+arm) for s in ['base','half'] for k in range(4) for arm in 'mp']
def extract(base):
 rows=[];data={}
 for s,tag in jobs:
  p=Path(base)/('half' if s=='half' else '.')
  ref={(r['root'],int(r['g']),r['stage']):int(r['D']) for r in csv.DictReader(open(p/'out/transfer.csv'))}
  prev=None
  for g in range(1,9):
   path=p/'lineage'/f'{tag}_G{g}.npz'
   z=np.load(path)
   digest=hashlib.sha256(path.read_bytes()).hexdigest()
   assert z['eligible'] and ((z['serial']<10000)&(z['serial']>=0)).all()
   full=z['birth']*10000+z['serial']
   assert len(np.unique(full))==len(full)
   if prev is not None:
    assert np.array_equal(full[full<10000*g],prev)
   for j,stage in enumerate(['body','piece']):
    prefix=f'{s}_{tag}_{2*(g-1)+j}'
    ids=full[z['keep']];x=z['x']
    assert np.array_equal(x,z['fx'][z['keep']])
    if j: x=z['bx'][z['pick']];ids=ids[z['pick']];prev=ids
    data[prefix+'x']=x;data[prefix+'id']=ids;data[prefix+'oldest']=full.min()//10000
    data[prefix+'D']=ref[tag,g,stage]
    if not j:
     rem=np.setdiff1d(np.arange(len(full)),z["keep"]); data[prefix+"outside"]=z["fx"][rem];data[prefix+"oid"]=full[rem]
    rows.append(dict(s=s,tag=tag,g=g,stage=stage,n=len(ids),original=path.name,sha256=digest,oldest_all=full.min()//10000,oldest_here=ids.min()//10000,original_D=ref[tag,g,stage]))
 save('archive.csv',rows)
 np.savez_compressed('states.npz',**data)
def run(job):
 s,tag=job
 raw=np.load('states.npz');rows=[];store={}
 for j in range(16):
  p=f'{s}_{tag}_{j}'
  x=raw[p+'x'];ids=raw[p+'id']; c=candidates(x)
  k,O,_=_local(x,cKDTree(x),.15,1.35);D,n=centers(*bridges(x,k,O))
  assert len(D)==raw[p+'D']
  store[p+'D']=D
  for rule,params in rules.items():
   i,R=choose(c,**params)
   store[p+rule+'i']=i;store[p+rule+'R']=R
   rows.append(dict(s=s,tag=tag,j=j,g=j//2+1,stage=['body','piece'][j%2],rule=rule,n=len(x),D=len(D),centers=len(i),common=len(np.intersect1d(i,D)),fresh=sum(ids[i]//10000==j//2+1),oldest=int(raw[p+'oldest'])))
 print(s,tag,flush=True)
 return rows,store
if __name__=='__main__':
 if len(sys.argv)>1:extract(sys.argv[1])
 from concurrent.futures import ProcessPoolExecutor
 with ProcessPoolExecutor(2) as pool:
  rows=[];store={}
  for r,v in pool.map(run,jobs):rows+=r;store.update(v)
 save('counts.csv',rows);np.savez_compressed('orders.npz',**store)

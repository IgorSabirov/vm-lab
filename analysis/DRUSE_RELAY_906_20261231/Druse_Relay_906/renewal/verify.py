"""Independent checks on fitted sites, tabulations, and identity bookkeeping."""
import csv, collections
import numpy as np
from scipy.spatial.distance import cdist
from scipy.spatial import cKDTree
from layers import template, rules
def read(n):return list(csv.DictReader(open(n+'.csv')))
def accumulation(raw,ords):
 states=centers=0
 table={(r['s'],r['tag'],int(r['j'])):r for r in read('counts') if r['rule']=='five'}
 assert len(table)==256
 for (s,tag,j),r in table.items():
  p=f'{s}_{tag}_{j}'
  keys=raw[p+'id'];x=raw[p+'x'];tr=ords[p+'fiveR'];id_=ords[p+'fivei']
  assert len(set(keys))==len(keys)==len(x)
  assert np.allclose(np.linalg.det(tr),1,atol=1.e-9,rtol=0)
  assert np.allclose(tr@tr.transpose(0,2,1),np.eye(3),atol=1.e-9,rtol=0)
  assert len(id_)==int(r['centers'])==len(set(id_))
  assert int(r['D'])==len(ords[p+'D'])
  assert int(r['common'])==len(set(id_)&set(ords[p+'D']))
  if j%2==0:
   outside=raw[p+'oid'];assert len(set(outside)&set(keys))==0
   full=set(keys)|set(outside)
   assert min(full)//10000==int(raw[p+'oldest'])
   if j>0:
    prev=set(raw[f'{s}_{tag}_{j-1}id'])
    assert {q for q in full if q//10000<j//2+1}==prev
  else:
   assert set(keys)<=set(raw[f'{s}_{tag}_{j-1}id'])
  tree=cKDTree(x)
  pts=(x[id_,None]+template@tr).reshape(-1,3)
  # Radius search and a direct norm, independent of closest-neighbour selection.
  sites=tree.query_ball_point(pts,.27)
  assert max(map(len,sites),default=0)<=1
  hit=np.fromiter(map(len,sites),int).reshape(-1,18)
  assert (hit[:,:6].sum(1)>=4).all()
  assert (hit[:,6:].reshape(-1,4,3).sum(2)>=2).all()
  if len(id_):
   k=len(id_)//2
   assert np.array_equal(cdist(pts[18*k:18*(k+1)],x).min(1)<=.27,hit[k])
  states+=1;centers+=len(id_)
 print('Frames',states,'CBABC centres',centers)
def check_paths():
 A=read('paths');B=read('support')
 assert len(A)==16*7*4*3 and len(B)==16*7*2*2
 assert len(read('phase'))==16*7*3
 assert len(read('depth'))==16*28*2*2
 assert len(read('reach'))==16*sum(range(4,17,2))*4
 assert len(read('edges'))==16*15*4*3
 for r in read('phase'):
  assert int(r['plane'])==sum(int(r[m]) for m in 'ABC')<=int(r['targets'])
 for r in read('depth'):
  assert int(r['all19_far'])<=int(r['all_far'])<=int(r['center_far'])<=int(r['young'])<=int(r['n'])
  assert int(r['single19_far'])<=int(r['single19'])<=int(r['young19'])<=int(r['young'])
 for r in read('depth_witness'):
  ids=list(map(int,r['ids'].split()))
  assert len(ids)==len(set(ids))==int(r['n']) and min(ids)//10000>int(r['g'])
  assert ids[0]==int(r['center'])
 for r in read('shuffle_summary'):assert int(r['total'])==256
 print('Window counts',len(A),len(B))
if __name__=='__main__':
 accumulation(np.load('states.npz'),np.load('orders.npz'));check_paths()

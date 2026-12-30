"""Checks raw array consistency, zero founders, independent graph tests, the reported summaries and reverse comparisons."""
from pathlib import Path
import numpy as np,hashlib,csv,subprocess,sys
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
def rows(f):return list(csv.DictReader(open(f+'.csv')))
def cp(x,cut=2.3):
 i,j=cKDTree(x).query_pairs(cut,output_type='ndarray').T
 n,a=connected_components(coo_matrix((np.ones(len(i)),(i,j)),shape=(len(x),len(x))),directed=False)
 return [np.where(a==k)[0]for k in np.argsort(-np.bincount(a),kind='stable')]
def dz(y):return y-y.mean(0)
def check():
 D=Path('../du/data/states')
 p=np.load(D/'p0m_vac.npz');ids=np.load(D/'p0m_vac-ids.npz');m=np.load(D/'p0m_vac-break.npz')
 assert int(p['old'])==222 and len(ids['pid'])==1622
 assert np.array_equal(p['x'][-1,ids['pid']],m['x'][0])
 nine=set([85,88,118,122,148,152,177,562,1641])
 f=np.load('ancestor/frames.npz');assert set(f['parent'][f['first_centers']])==nine
 assert len(f['raw_centers'])==50 and len(f['raw_fresh'])==9
 for kind,name,side in [('raw','raw',1),('sister','raw',0),('rot','rot',1)]:
  a=np.load('data/'+kind+'.npz');z=ids['i'+str(side)];pid=ids['pid'][z]
  d=np.load(D/f'd0m_vac_{side}_{name}.npz')
  assert np.array_equal(d['x'][-1,a['sel']],a['x'])
  if kind!='rot':assert np.array_equal(dz(m['x'][-1,z]),d['x'][0,:len(z)])
  assert np.array_equal(pid,a['origin'][:len(z)])
  assert np.array_equal(a['born'][:len(z)],(pid>=222).astype(int))
  assert np.all(a['born'][len(z):]==2)
 print('G1 to G2 provenance OK')
 A=rows('data/all_breaks');assert len(A)==112
 for row in A:
  tag=row['tag'];g=np.load('data/'+tag.split('-')[0]+'.npz');ids=np.load('cases/'+tag+'-ids.npz')
  b=np.load('cases/'+tag+'.npz')
  assert np.array_equal(g['x'],b['x'][0])and np.array_equal(g['v']*ids['sign']+ids['dv'],b['v'][0])
  x=b['x'][-1];ix=ids['ix'];origin=g['born']
  assert not (origin[ix]==0).any() and len(ix)==int(row['n'])
  target=2 if 'W'in tag or 'P'in tag else 1
  expect=next((k for k in cp(x)if min(origin[k])>=target),np.empty(0,int))
  assert np.array_equal(ix,expect),tag
 print(len(A),'breakups, all selected pieces are natural components and founder-free')
 trials=rows('data/trials');assert len(trials)==56
 for r in trials:
  tag=r['tag'];k=r['key'];t=np.load('growth/'+tag+'_'+k+'.npz')
  bg=int(''.join(c for c in k if c.isdigit()));b=np.load('growth/bath'+str(bg)+'.npz')
  ix=np.load('cases/'+tag+'-ids.npz')['ix'];n=len(ix);g=np.load('cases/'+tag+'.npz')
  assert n==int(t['old'])and n>=40
  assert np.array_equal(t['x'][0,:n],dz(g['x'][-1,ix]))
  assert np.array_equal(t['x'][0,n:],b['x'])
  v=dz(g['v'][-1,ix]);v=v if 'mix'not in k else np.random.default_rng(3017+bg).permutation(v)
  assert np.array_equal(t['v'][0,:n],v)
  assert np.array_equal(t['v'][0,n:],b['v']*(1 if tag.endswith('p')else -1))
  jj=cp(t['x'][-1],1.48)[0]
  assert len(jj)==int(r['body'])and np.sum(jj>=n)==int(r['fresh'])
  assert all(int(i)>=n for i in r['ids'].split())
  assert int(r['positive'])==int(float(r['first'])<.35 and float(r['second'])<.35 and int(r['linkcluster'])>=3)
 def pick(keys):return [r for r in trials if r['tag'].startswith('raw-042-010-')and r['key'] in keys]
 for keys,expected in [(list('0123'),(8,6,1,3)),(list(map(str,range(10,14))),(8,7,1,5))]:
  q=pick(keys);assert (len(q),sum(int(v['positive']) for v in q),sum(v['registered']=='0'for v in q),sum(v['positive']=='1'and int(v['deepcluster'])>=3 for v in q))==expected
 q=pick(list('0123'));assert all(r['alt1']==r['alt2']==r['alt3']=='0'and r['tight']==r['ang8']==r['linkcluster'] for r in q)
 for r in pick(['2']):
  t=r['tag'];positive=t.endswith('p');d=np.load('growth/'+t+'_2.npz');u=int(d['old'])
  assert tuple(int(r[k])for k in ['body','linkcluster','deepcluster'])==((1456,13,7)if positive else (1473,17,9))
  assert (cKDTree(d['x'][-1,:u]).query(d['x'][-1,list(map(int,r['deepids'].split()))])[0]>1.4).all()
  s=rows('data/time_'+t+'_2');assert len(s)==317 and all(int(a['edges'])==60 for a in s if a['stage']=='growth')
  a=np.load('data/raw.npz');j=np.load('cases/'+t+'-ids.npz')['ix']
  assert not nine.intersection(a['origin'][j])
  hits=next(r for r in rows('data/G2G3')if r['tag']==t and r['key']=='2')
  assert set(a['sel'][j[list(map(int,hits['retained'].split()))]])=={1193,1451,1469,1874,1999}
  carrier=np.where(a['sel'][j]==1193)[0][0]
  for row in s:assert int(j[carrier] if row['stage']=='break'else carrier)in set(map(int,row['ids'].split()))
 assert len(rows('data/cold'))==59 and all(r['retained']=='0' for r in rows('data/cold'))
 fine=rows('ancestor/fine');assert sum(int(r['orig_count'])>0 and int(r['next_count'])>0 for r in fine)==6
 e=fine[-1];assert (e['root_FCC'],e['next_count'],e['next_cluster'],e['next_deep_linked'])==('7','33','7','2')
 assert abs(float(e['shift_root_lo'])-.62)<.001
 print('56 G3 growth cases, primary and supplementary counts, marker 1193, layer shift OK')
 subprocess.run([sys.executable,'rev/verify.py'],check=True)
if __name__=='__main__':check()

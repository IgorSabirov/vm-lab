"""Sanity checks of the saved experiment. Python + NumPy, no LAMMPS required."""
from pathlib import Path
import csv,hashlib
import numpy as np
D=Path('data')
if Path('SHA256SUMS').exists():
 lines=Path('SHA256SUMS').read_text().splitlines()
 for line in lines:
  h,p=line.split('  ',1)
  assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==h,p
 print('SHA256:',len(lines))
def read(t):
 with open(D/'tables'/(t+'.csv'))as f:return list(csv.DictReader(f))
def tag(t):return np.load(D/'states'/(t+'.npz'))
def avg(rows,key):return np.mean([float(r[key])for r in rows])
R=read('stats');assert len(R)==144
for row in R:
 n=row['tag'];frame=tag(n)
 assert frame['j'][0]==0 and frame['j'][-1]==len(frame['thermo'])
 assert frame['x'].shape==frame['v'].shape
 assert np.isfinite(frame['x']).all() and np.isfinite(frame['v']).all()
 assert frame['x'].shape[1]-int(frame['old'])==(1250 if n.startswith('d') else 1450)
 assert int(row['size'])==int(row['old_keep'])+int(row['fresh'])
K=read('break');assert len(K)==16
for r in K:
 t=r['tag']; assert float(r['min_sep'])>2.3
 base=tag(t);v=tag(t+'-ids');z=tag(t+'-break')
 assert np.array_equal(base['x'][-1,v['pid']],z['x'][0])
 assert np.array_equal(base['v'][-1,v['pid']]+v['dv'],z['v'][0])
 for j in (0,1):
  a=v['i'+str(j)]
  offspring=tag('d'+t[1:]+'_'+str(j)+'_raw')
  for key in ('x','v'):
   y=z[key][-1,a]
   assert np.allclose(y-y.mean(0),offspring[key][0,:len(a)],rtol=0,atol=1e-13)
print('144 runs, 16 fractures, 32 matched fragment identities')
T=read('interventions');assert len(T)==32
wins=sum(float(r['S_correct'])>float(r['S_unturned'])for r in T)
assert wins==31
print('wins',wins,'S6',*[avg(T,k)for k in ('S_correct','S_unturned','S_shuffled')])
for k in ('parent','piece'):print('shape',k,avg([r for r in read('envelope')if r['obj']==k],'r'))
G=read('relief')
P=[r for r in G if r['case'].startswith('p')and r['case'].endswith(('vac','twin'))]
J=[r for r in G if r['case'].startswith('d')]
assert len(P)==16 and len(J)==32
dr={r['case'][1:] for r in P if float(r['gap'])>=1.10}
assert len(dr)==3 and sum(float(r['gap'])>=1.10 for r in J)==25
assert sum(float(r['gap'])>=1.10 and r['case'][1:].rsplit('_',2)[0]in dr for r in J)==5
print('G1 / G2 with 1.10 clearance: 3/16, 25/32, incl 5/6')
a=read('carrier')
for k in (1,0):
 raw=[r for r in a if r['kind']!='echo'and bool(int(r['incoming']))==k]
 assert len(raw)==(10 if k else 22)
 assert all(bool(int(r['daughter_new']))==k for r in raw)
 b=[r for r in read('newbath')if int(r['predict'])==k]
 assert {r['tag']for r in b}=={r['tag'] for r in raw}
 for r in b:
  name=r['tag'];d=np.load(D/'newbath'/(name+'.npz'));m=int(d['old'])
  for key in ('x','v'):
   assert np.array_equal(d[key][0,:m],tag(name)[key][0,:m])
   gas=np.load(D/'newbath'/('gas'+name[1]+'.npz'))
   assert np.array_equal(d[key][0,m:],gas[key]*(-1 if name[2]=='m'and key=='v'else 1))
 print('new gas, prediction',k, 'hits',sum(int(r['hit'])for r in b),'of',len(b))
pt=[r for r in read('point') if not r['tag'].endswith('perfect')and r['intact']=='1' and r['atoms_in_045']=='0']
assert [sum(r['stage'].startswith(s) for r in pt)for s in ('initial','parent','child')]==[48,16,1]
print('vacancy sites 48 / 16 / 1')
total=n=e=0
for t in ('kid0','kid1','break','grow'):
 f=np.load(D/'echo'/(t+'.npz'));inv=np.load(D/'echo'/(t+'_inverse.npy'))
 assert np.array_equal(f['hashes'],inv[::-1]);total+=len(inv)
 h=f['residual'];n+=h.size;e+=np.count_nonzero(h)
 assert (np.abs(h)<=1).all()
 if t=='grow':
  digest=hashlib.sha256()
  for key in ('x','v'):digest.update(np.rint(2**32*tag('p2m_twin')[key][0]).astype(np.int64).tobytes())
  assert digest.hexdigest()==inv[-1]
print('exact checks',total,'residual nonzero',e,'/',n)
assert (total,e,n)==(794,86569,4081500)
print('OK')
def pulse_check():
 q=read('pulse')
 assert len(q)==328
 a=[r for r in q if r['protocol']=='with'and r['plane']=='0']
 assert len(a)==41 and [int(r['sided'])>0 for r in a]==[False]*6+[True]*35
 assert a[6]['time']=='1.44'and int(a[-1]['cluster'])==9
 assert all(int(r['sided'])==0 for r in q if r['protocol']=='without'or r['plane']!='0')
 w=np.load(D/'pulse/with.npz');z=np.load(D/'pulse/without.npz')
 assert np.array_equal(w['x'][0],z['x'][0])
 s=tag('p0m_vac-break')
 for key in ('x','v'):assert np.array_equal(w[key][s['j']],s[key])
 print('V0- pulse control: 35/41 vs 0/41. Matched original fracture.')
pulse_check()

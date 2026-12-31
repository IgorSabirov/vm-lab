"""Cross-check only the four intact paths, with direct ID sets and explicit shortest relays."""
import numpy as np,csv,collections
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation
from layers import save
def read(p):return list(csv.DictReader(open(p+'.csv')))
def key(r):return r['s'],r['tag'],int(r['g']),int(r['k'])
def parse(s):return list(map(int,s.split()))
def angle(R,S):
 z=abs(R[2]@S[2])
 H=np.array([[1.,0,0],[-.5,np.sqrt(.75),0],[-.5,-np.sqrt(.75),0]])
 return z>=np.cos(np.pi/15) and ((H@R)@(H@S).T).max(0).min()>=np.cos(np.pi/12)
def stamp(row):
 vals=parse(row['sites'])
 assert len(set(vals+[int(row['center'])]))==19
 return tuple(frozenset(vals[a:b]) for a,b in [(0,6),(6,9),(9,12),(12,15),(15,18)])
def run():
 raw=np.load('states.npz');ordr=np.load('orders.npz')
 groups=collections.defaultdict(list);data=collections.defaultdict(dict)
 for row in read('intact_path'):groups[key(row)].append(row)
 for row in read('intact_sites'):data[key(row),int(row['j'])][int(row['center'])]=stamp(row)
 path=[];checks=[]
 for K,rows in groups.items():
  s,t,g,k=K
  H=np.array([[1.,0,0],[-.5,np.sqrt(.75),0],[-.5,-np.sqrt(.75),0]])*1.1/np.sqrt(3)
  d=np.array([0.,0,1.1*np.sqrt(2/3)])
  ideal=[np.array([a-b for a in H for b in H if np.linalg.norm(a-b)>.1]),H+d,H-d,-H+d*2,-H-d*2]
  prev=None;old={};best={};allpairs=[]
  for row in rows:
   j=int(row['j']);pref=f'{s}_{t}_{j}';ids=raw[pref+'id'];X=raw[pref+'x']
   if j==2*k-2:assert min(np.r_[ids,raw[pref+'oid']])//10000>g
   L=data[K,j]
   F=dict(zip(ids[ordr[pref+'fulli']],ordr[pref+'fullR']))
   x=dict(zip(ids,X));err=0.
   for a,blocks in L.items():
    for site,pattern in zip(blocks,ideal):
     xyz=[x[b]-x[a] for b in site]
     q=cdist(xyz,pattern@F[a])
     assert np.all((q<=.27).sum(0)==1) and np.all((q<=.27).sum(1)==1)
     err=max(err,q.min(0).max())
   adj={a:set() for a in L}
   for a in L:
    for b in L:
     v=x[a]-x[b]
     if a!=b and np.linalg.norm(v)<=1.35 and max(abs(v@F[a][2]),abs(v@F[b][2]))<=.55 and angle(F[a],F[b]):adj[a].add(b)
   cluster={next(iter(L))}
   for _ in L:cluster.update(set().union(*(adj[b] for b in cluster)))
   assert cluster==set(L)
   if prev is None:
    best={a:(0,[(j,a)]) for a in L};n=0;nlinks=0
   else:
    p,oldX,oldF,oldL,required=prev
    common=sorted(set(oldX)&set(x))
    A=np.array([oldX[a] for a in common]);B=np.array([x[a] for a in common])
    rot=Rotation.align_vectors(B-B.mean(0),A-A.mean(0))[0].as_matrix().T
    keep=set()
    for a in set(oldL)&set(L):
     u=oldF[a]@rot
     q=L[a]
     if u[2]@F[a][2]<0:q=(q[0],q[2],q[1],q[4],q[3])
     if oldL[a]==q and angle(u,F[a]):keep.add(a)
    assert set(required)==keep
    best={a:(best[a][0],best[a][1]+[(j,a)]) for a in keep}
    n=len(keep);nlinks=len(set.union(*[set.union(set([a]),*map(set,L[a])) for a in keep]))
    allpairs.append(n)
   # Bellman relaxation gives the least number of changes within these certified components.
   for _ in L:
    for a in sorted(L):
     for b in sorted(adj[a]):
      if b in best and (a not in best or best[a][0]>best[b][0]+1):
       best[a]=(best[b][0]+1,best[b][1]+[(j,a)])
   assert set(best)==set(L)
   checks.append(dict(s=s,tag=t,g=g,k=k,j=j,centers=len(L),matched_from_prev=n,distinct_shared_atoms=nlinks,max_site_error=err))
   prev=j,x,F,L,parse(row['to_next'])
  assert min(allpairs)==int(rows[0]['bottleneck'])
  steps,chain=min(best.values())
  for idx,(j,a) in enumerate(chain):
   others=set().union(*data[K,j][a]);atoms={a}|others
   path.append(dict(s=s,tag=t,g=g,k=k,minimum_in_path=steps,order=idx,j=j,center=a,inherited=sum(q//10000<=g for q in atoms),sites=' '.join(map(str,sorted(others)))))
  print(K,'bridges',allpairs,'handoffs',steps)
 save('direct_check.csv',checks);save('minimal_relay.csv',path)
if __name__=='__main__':run()

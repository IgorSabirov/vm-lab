"""Matched domains of the incoming V0- B grain. Invoke from ancestor/ or set code dir on PYTHONPATH.
Only analyses data already present in ../data, ../cases and ../growth. No LAMMPS evolution.
The transferred (111) plane has been fixed before G2 growth in audit.py.
"""
import sys
from pathlib import Path
for directory in (Path('../code'), Path('../../du/code')):
 if directory.exists():sys.path.insert(0,str(directory.resolve()))
from measure import *
from seam import section
def reg(x,y):
 a=fit(x,y);v=y.mean(0)-x.mean(0)@a
 return a,v,np.sqrt(np.mean(((x@a+v-y)**2).sum(1)))
def parse(v):return np.array(list(map(int,v['new_ids'].split())),int)
def wfile(path,arr):
 with open(path,'w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(arr[0]));w.writeheader();w.writerows(arr)
def cset(Y,ii):
 if not len(ii):return []
 return [ii[j]for j in comps(Y[ii],1.35)]
def joinids(a):return ' '.join(map(str,sorted(a)))
class Observe:
 def __init__(self,Y,m):
  self.m=m;self.Y=Y
  self.sel=comps(Y)[0]
  self.y=Y[self.sel];self.s=analyze(self.y,min_size=8)
  self.fcc=self.s['class_id']==1;self.hcp=self.s['class_id']==2
  self.fresh=self.sel>=m;self.bulk=(self.fresh & (cKDTree(Y[:m]).query(self.y)[0]>1.40))
  T=cKDTree(self.y)
  self.nbr={i:np.array(T.query_ball_point(self.y[i],1.35))for i in np.where(self.hcp)[0]}
 def check(self,U,o,lim=.55,theta=12.,axis=(1,1,1)):
  v=np.array(axis)/np.sqrt(3);M=2*np.outer(v,v)-np.eye(3)
  O=U@self.s['orientation'][self.fcc];A=np.zeros(len(self.y),bool);B=A.copy()
  A[self.fcc]=orientation_hits(O,np.eye(3))<theta
  B[self.fcc]=orientation_hits(O,M)<theta
  h=(self.y-o)@U.T@v
  allctr=[];new=[];deep=[]
  for i in np.flatnonzero(self.hcp&(np.abs(h)<lim)):
   jj=self.nbr[i]
   a=jj[A[jj]&(h[jj]>h[i]+.50)];b=jj[B[jj]&(h[jj]<h[i]-.50)]
   if len(a) and len(b):
    allctr.append(i)
    if self.fresh[i] and self.fresh[a].any() and self.fresh[b].any():
     new.append(i)
     if self.bulk[i]and self.bulk[a].any()and self.bulk[b].any():deep.append(i)
  return (self.sel[allctr],self.sel[new],self.sel[deep])
def intersection(X,Y):return np.intersect1d(X,Y)
def stats(O,U,o,H,lim=.55,angle=12.):
 allctr,new,deep=O.check(U,o,lim,angle)
 groups=cset(O.Y,allctr)
 linked=np.array([i for g in groups if len(intersection(g,H)) for i in g],int)
 # Work entirely within fresh triplets when measuring the size of the new component.
 shared=intersection(linked,new);fresh_groups=cset(O.Y,shared)
 return dict(surviving=len(intersection(allctr,H)),new=len(new),new_cluster=max((len(i) for i in cset(O.Y,new)),default=0),deep=len(deep),linked=len(shared),cluster=max((len(i)for i in fresh_groups),default=0),deep_linked=len(intersection(deep,shared)),linked_ids=joinids(shared),surviving_ids=joinids(intersection(allctr,H)))
def run():
 info=np.load('frames.npz');U=info['raw_U'];o=info['raw_o']
 p=np.load('../data/raw.npz')
 X=p['x'];Z=analyze(X,min_size=8)
 records=[];transit=[]
 for sign in ('p','m'):
  tag='raw-042-010-'+sign
  ix=np.load('../cases/'+tag+'-ids.npz')['ix']
  P=p['sel'][ix]
  assert not np.any(p['born'][ix]==0)
  x=X[ix];m=len(x)
  H=np.flatnonzero(np.isin(P,info['raw_centers']))
  Q=np.flatnonzero(np.isin(P,info['raw_fresh']))
  I=np.flatnonzero(np.isin(P,info['first_centers']))
  z=np.load('../cases/'+tag+'.npz');Y=dz(z['x'][-1,ix])
  assert np.array_equal(z['x'][0,ix],x)
  S=Observe(Y,m);assert len(S.sel)==m
  dist=cKDTree(x[H]).query(x)[0]
  distQ=cKDTree(x[Q]).query(x)[0]
  regions={};original={}
  for d in Z['summary']['grains']:
   a=np.flatnonzero(Z['grain_id'][ix]==d['id'])
   if len(a)>=8:
    label='FCC'+str(d['id']);regions[label]=a;original[label]=d['size']
  assigned=sum(len(q)for q in regions.values())
  regions['shell']=np.flatnonzero(distQ<1.40);regions['entire']=np.arange(m)
  snapshots=[]
  for key in range(4):
   path=Path('../growth/'+tag+'_'+str(key)+'.npz')
   if not path.exists():continue
   t=np.load(path);y=t['x'][-1]
   assert int(t['old'])==m and np.allclose(t['x'][0,:m],Y,atol=1e-12,rtol=0)
   snapshots.append((key,Observe(y,m)))
  for name,a in regions.items():
   R,t,eb=reg(x[a],Y[a]);C=U@R;d=o@R+t
   hits=S.check(C,d)[0]
   root=intersection(hits,H);strong=intersection(root,Q)
   br=dict(case=tag,source=name,size=m,assigned=assigned,unassigned_fraction=(m-assigned)/m,domain_G2=original.get(name,''),n=len(a),contacts=sum(dist[a]<1.35),pure_contacts=sum(distQ[a]<1.35),break_rms=eb,initial9=len(I),came=len(H),came_new=len(Q),after=len(root),after_new=len(strong),ids_g2=joinids(P[root]))
   transit.append(br)
   for key,O in snapshots:
    B,v,eg=reg(Y[a],O.Y[a]);V=C@B;w=d@B+v
    s=stats(O,V,w,root);narrow=stats(O,V,w,root,.35,12.);strict=stats(O,V,w,root,.35,8.)
    strongest=stats(O,V,w,strong)
    checks=[len(O.check(V,w,axis=axis)[1]) for axis in [[-1,1,1],[1,-1,1],[1,1,-1]]]
    if name=='FCC1'and key==0:
     check=section(O.Y,m,O.sel,V,w,np.eye(3))[0]
     assert (check['sided'],check['cluster'],check['allShell'])==(s['new'],s['new_cluster'],s['deep'])
    rec=dict(**br,bath=key,growth_rms=eg,rms_pass=int(eb<.35 and eg<.35),
        **s,narrow_cluster=narrow['cluster'],tight_cluster=strict['cluster'],seeded_by_new_G2_cluster=strongest['cluster'],other1=checks[0],other2=checks[1],other3=checks[2])
    records.append(rec)
 wfile('transition.csv',transit);wfile('domains_g3.csv',records)
 print('n',len(records))
 for r in records:
  if r['source']in ['FCC1','FCC2','shell']:
   print(r['case'],r['source'],r['bath'],round(r['break_rms'],3),round(r['growth_rms'],3),r['after'],r['surviving'],r['new'],r['cluster'],r['narrow_cluster'],r['tight_cluster'],r['deep_linked'],r['other1'],r['other2'],r['other3'])
if __name__=='__main__':run()

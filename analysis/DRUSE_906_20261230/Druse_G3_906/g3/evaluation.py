"""All detection is in physical coordinates registered from the old material only."""
from third import *
from functools import lru_cache
from scipy.spatial import cKDTree
import csv
F=np.load('ancestor/frames.npz')
def groups(x,v):
 a=np.asarray(sorted(v),dtype=int)
 if not len(a):return []
 return [set(a[g])for g in comps(x[a],1.35)]
def biggest(x,v):return max([len(s)for s in groups(x,v)]or [0])
def find(z,n,U,o,plane=0,ang=12,band=.55,lims=.15,sel=None,analysis=None):
 if sel is None:sel=comps(z)[0]
 x=(z[sel]-o)@U.T
 h=analyze(x,min_size=8,max_rms=lims)if analysis is None else analysis
 u=np.array([[1,1,1],[-1,1,1],[1,-1,1],[1,1,-1]][plane])/np.sqrt(3);height=x@u
 f=h['class_id']==1; g=h['class_id']==2
 a=np.zeros(len(sel),bool);b=a.copy()
 a[f]=orientation_hits(h['orientation'][f],np.eye(3))<ang
 b[f]=orientation_hits(h['orientation'][f],2*np.outer(u,u)-np.eye(3))<ang
 free=sel>=n;deep=cKDTree(z[:n]).query(z[sel])[0]>1.4 if n else np.ones(len(sel),bool)
 tree=cKDTree(x); allc=set();new=set();strict=set()
 for i in np.flatnonzero(g&(np.abs(height)<band)):
  j=np.asarray(tree.query_ball_point(x[i],1.35))
  ll=j[a[j]&(height[j]>height[i]+.5)];rr=j[b[j]&(height[j]<height[i]-.5)]
  if not(len(ll)and len(rr)):continue
  allc.add(sel[i])
  if free[i]and free[ll].any()and free[rr].any():new.add(sel[i])
  if deep[i]and deep[ll].any()and deep[rr].any():strict.add(sel[i])
 return allc,new,strict,h
def connected(z,allc,start):
 live=set()
 for g in groups(z,allc):
  if g & start:live|=g
 return live
def fields(v):return ' '.join(map(str,sorted(v)))
def RMS(q):return round(float(q),6)
def reg(x,y,ix,U,o):
 a,b,r=rigid(x[ix],y[ix])
 return U@a,o@a+b,r
@lru_cache(maxsize=100)
def source_info(tag):
 p,j,x,y,v,h,b=get(tag);k=tag.split('-')[0];old=p['origin'][j]
 if k=='sister':
  U=p['M'];o=p['C'];A=set();seedH=set()
 else:
  U=F[k+'_U'];o=F[k+'_o']
  A=set(np.flatnonzero(np.isin(p['sel'][j],F[k+'_centers'])))
  seedH=set(np.flatnonzero(np.isin(p['sel'][j],F[k+'_fresh'])))
 anchors=np.flatnonzero(cKDTree(x[list(seedH)]).query(x)[0]<1.4) if seedH else np.arange(len(y))
 if len(anchors)<4:anchors=np.arange(len(y))
 M,c,err=reg(x,y,anchors,U,o)
 S,_,_,_=find(y,0,M,c,sel=np.arange(len(y)));base=A&S
 link=connected(y,S,base)
 T0=T(v);Z=y.T@y;w=np.linalg.solve(np.trace(Z)*np.eye(3)-Z,np.cross(y,v).sum(0));thermal=np.sum((v-np.cross(w,y))**2)/(3*len(y)-6)
 B=np.load('cases/'+tag+'.npz');end=B['x'][-1];sep=cKDTree(np.delete(end,j,axis=0)).query(end[j])[0].min()
 rec=dict(tag=tag,n=len(j),seed=sum(b==0),g1=sum(b==1),g2=sum(b==2),orig9=sum(np.isin(old,[85,88,118,122,148,152,177,562,1641])),from50=len(A),from9new=len(seedH),anchors=len(anchors),rbreak=RMS(err),Tin=RMS(T0),Tint=RMS(thermal),sep=RMS(sep),sidedIn=len(S),same=len(base),sameFresh=len(seedH&base),inCluster=biggest(y,link),g2ids=fields(A),new2ids=fields(seedH),baseids=fields(base),shellids=fields(anchors))
 return rec,y,anchors,M,c,base,link
def measure(tag,k,extra=False,saveframes=False):
 rec,y,anchors,M,c,base,link=source_info(tag)
 data=np.load(G/f'{tag}_{k}.npz')
 n=int(data['old']);assert len(y)==n and np.array_equal(y,data['x'][0,:n])
 z=data['x'][-1];sel=comps(z)[0];U,o,err=reg(y,z[:n],anchors,M,c)
 a,nn,d,h=find(z,n,U,o,sel=sel)
 alive=connected(z,a,base)
 live=alive&nn;strict=d&alive
 row=dict(tag=tag,key=k,n=n,body=len(sel),old_in=sum(sel<n),fresh=sum(sel>=n),first=rec['rbreak'],second=RMS(err),same3=len(a&base),sided=len(nn),cluster=biggest(z,nn),allShell=len(d),linked=len(live),linkcluster=biggest(z,live),deep=len(strict),deepcluster=biggest(z,strict),registered=int(err<.35 and rec['rbreak']<.35),positive=int(err<.35 and rec['rbreak']<.35 and biggest(z,live)>=3),ids=fields(live),deepids=fields(strict),anchorslive=fields(base&a))
 if extra:
  for name,kw in [('tight',dict(band=.35)),('wide',dict(band=.75)),('ang8',dict(ang=8)),('ang16',dict(ang=16)),('rms12',dict(lims=.12)),('rms18',dict(lims=.18))]+[('alt'+str(i),dict(plane=i))for i in (1,2,3)]:
   q,r,s,_=find(z,n,U,o,sel=sel,analysis=None if 'lims'in kw else h,**kw)
   row[name]=biggest(z,r if name.startswith('alt')else r&connected(z,q,base))
  row['fcc']=sum(h['class_id']==1);row['hcp']=sum(h['class_id']==2)
  row['RMSfull']=RMS(rigid(y,z[:n])[2])
 return row
def writeout(name,rows):
 with open('data/'+name+'.csv','w')as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':
 src=[]
 for f in sorted(Path('cases').glob('*-ids.npz')):
  tag=f.stem[:-4]
  if len(np.load(f)['ix'])>=40:
   r=source_info(tag)[0];src.append(r)
   if r['rbreak']<.35 or r['inCluster'] or '042-010' in tag:print('in',*(r[k]for k in ['tag','n','g1','rbreak','sameFresh','inCluster']),flush=True)
 writeout('chips',src)
 trial=[]
 for f in sorted(G.glob('*_*.npz')):
  if f.name.startswith('blank'):continue
  tag,k=f.stem.rsplit('_',1)
  r=measure(tag,k,True);trial.append(r);print('out',*(r[t]for t in ['tag','key','second','same3','sided','cluster','linkcluster','deep','positive','tight']),flush=True)
 writeout('trials',trial)

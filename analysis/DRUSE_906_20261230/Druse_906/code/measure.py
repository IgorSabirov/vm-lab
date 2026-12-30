import csv,glob
from nextgen import *
from grains import _match,_polar
from scipy.special import sph_harm_y
from functools import lru_cache
from collections import Counter
tab=Path('data/tables')
def write(n,rows):
 with (tab/n).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def fit(a,b):
 return _polar(dz(a).T@dz(b))
def scores(x):
 i,j=cKDTree(x).query_pairs(1.4,output_type='ndarray').T
 r=x[i]-x[j];r/=np.linalg.norm(r,axis=1)[:,None]
 z=sph_harm_y(6,np.arange(-6,7)[None,:],np.arccos(np.clip(r[:,2:3],-1,1)),np.arctan2(r[:,1:2],r[:,0:1])).mean(0)
 return z/np.linalg.norm(z),float(np.linalg.norm(z)*np.sqrt(4*np.pi/13))
def qsim(a,b):return round(float((a.conj()*b).sum().real),7)
def Dirs(n):
 t=np.arange(n)+.5;z=2*t/n-1;u=t*np.pi*(3-np.sqrt(5))
 return np.stack([np.sqrt(1-z*z)*np.cos(u),np.sqrt(1-z*z)*np.sin(u),z],axis=1)
axes=Dirs(384)
def shape(x):
 h=np.partition(dz(x)@axes.T,-5,axis=0)[-5:].mean(0)
 z=h-h.mean()
 return z/np.linalg.norm(z),np.std(h)/h.mean()
@lru_cache(maxsize=34)
def loaded(tag):
 d=np.load(path/(tag+'.npz'));n=int(d['old']);x=d['x'];v=d['v']
 return x[0],v[0],x[-1],v[-1],n
def countnear(x,y):
 return int((cKDTree(x).query(y)[0]>1.40).sum())
def contacts(x):
 return set(map(tuple,cKDTree(x).query_pairs(1.4,output_type='ndarray')))
def compstats(x,old):
 cc=comps(x);z=cc[0]
 if old and sum(z<old)<old/2:z=max(cc,key=lambda a:sum(a<old))
 a=analyze(x[z]);s=a['summary'];k=a['class_id']
 new=z>=old;newbulk=new.copy()
 if old:newbulk&=cKDTree(x[:old]).query(x[z])[0]>1.40
 keep=lambda v:int(v.sum())
 row=dict(size=len(z),old_keep=keep(~new),fresh=keep(new),fcc=s['fcc'],hcp=s['hcp'],exposed=s['n_distinct_exposed'],twincontacts=sum(i['twin_candidate'] for i in s['pairs']),new_fcc=keep(new&(k==1)),new_hcp=keep(new&(k==2)),only_new_centers=keep(newbulk),only_new_fcc=keep(newbulk&(k==1)),only_new_hcp=keep(newbulk&(k==2)))
 return row,z,a,newbulk
def orientation_hits(O,A):
 if not len(O):return np.empty(0)
 return _match(O.transpose(0,2,1)@A)[0]
def summarize(tag):
 x0,v0,x,v,n=loaded(tag);k=int(tag[1]);s=tag[2];kid=tag[0]=='d'
 kind=tag.split('_')[1];r=int(tag.split('_')[2])if kid else -1
 row,z,a,only=compstats(x,n);F=a['class_id']==1;new=z>=n
 out=dict(tag=tag,stage=2 if kid else 1,k=k,sign=s,kind=kind,part=r,mode=tag.split('_')[-1] if kid else 'base',**row)
 y=x[z[new]];q,mag=scores(y);out['new_q6']=mag
 if not n:return out
 A=fit(x0[:n],x[:n])
 Q=x0[:n];Z=y@A.T
 vq,_=scores(Q);zq,_=scores(Z)
 zqrot,_=scores(Z@R);zqopp,_=scores(Z@R.T)
 fh,_=shape(Q);zh,_=shape(Z)
 b0=contacts(Q);b1=contacts(x[:n])
 out.update(q_own=qsim(vq,zq),q_rot39=qsim(vq,zqrot),q_rotm39=qsim(vq,zqopp),q_lab=qsim(vq,q),surface_piece=qsim(fh,zh),old_edges=len(b0),old_edges_end=len(b1),old_edges_kept=len(b0&b1),rms_old=np.mean(np.sum((dz(Q)@A-dz(x[:n]))**2,1))**.5)
 # Frame transported using intact seed, then via each fragment's pre-fracture identities.
 if kid:
  pt=f'p{k}{s}_{kind}';px0,_,px,_,pn=loaded(pt)
  tr=np.load(path/(pt+'-ids.npz'))
  j=tr['pid'][tr['i'+str(r)]]
  B=fit(px[j],x[:n]);C=fit(px0[:pn],px[:pn])@B
  G=px[tr['pid']]
  pq,_=scores(G);cq,_=scores(y@B.T);ph,_=shape(G);ch,_=shape(y@B.T)
  out.update(q_parent=qsim(pq,cq),surface_parent=qsim(ph,ch))
  pre=px[j];pq,_=scores(pre);out['q_precut']=qsim(pq,cq)
  if out['mode']=='rot':
   vq0,_=scores(Q@R)
   out['q_wrong_unturned']=qsim(vq0,zq)
  if out['mode']=='raw':
   out['q_wrong_unturned']=qsim(vq,zqopp)
 else:C=A
 U=base(k);M=U@Rotation.from_rotvec(np.ones(3)*np.pi/np.sqrt(3)).as_matrix()
 OF=C@a['orientation'][F&new]
 d0=orientation_hits(OF,U);d1=orientation_hits(OF,M)
 for d in (8,12,16):
  out[f'matchA{d}']=int(sum(d0<d));out[f'matchB{d}']=int(sum(d1<d))
 # Compare to the observed closest FCC orientation of this shard, even if it has reconstructed since growth.
 G0=analyze(Q,min_size=8)['summary']['grains']
 out['initial_fcc_domains']=len(G0)
 out['strict_matches']=0;out['strict_rotated_matches']=0
 for qdir,nm in [(np.eye(3),'strict_matches'),(R,'strict_rotated_matches')]:
  if G0:
   Os=A@a['orientation'][F&only]
   d=np.min([orientation_hits(Os,qdir@np.array(g['axes'])) for g in G0],axis=0)
   out[nm]=int((d<12.).sum())
 return out
def allstats():
 rows=[]
 names=[f.stem for f in path.glob('*.npz') if f.stem[0] in 'pd' and '-' not in f.stem]
 for t in sorted(names):
  try:rows.append(summarize(t))
  except Exception as ex:print(t,ex);raise
 keys=list(dict.fromkeys(k for r in rows for k in r))
 write('stats.csv',[{k:r.get(k,'') for k in keys} for r in rows])
 print(len(rows))
def fracture():
 rows=[]
 for p in sorted(path.glob('p*-ids.npz')):
  tag=p.name.split('-')[0];ids=np.load(p);take=ids['pid'];x0,_,x,v,n=loaded(tag+'-break')
  d=np.load(path/(tag+'-break.npz'))
  h=d['thermo']
  a,b=ids['i0'],ids['i1'];q={'tag':tag,'total':n,'a':len(a),'b':len(b),'dust':n-len(a)-len(b),'min_sep':cKDTree(x[a]).query(x[b])[0].min(),'energy_drift_per_atom':(h[-1,5]-h[0,4])/n,'vsites_before':len(comps(x0,2.3)),'parts':len(comps(x,2.3))}
  for rr,j in enumerate([a,b]):
   before=contacts(x0[j]);after=contacts(x[j]);q[f'kept{rr}']=len(before&after)/len(before)
  rows.append(q)
 write('break.csv',rows)
if __name__=='__main__':fracture();allstats()

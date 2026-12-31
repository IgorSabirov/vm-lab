"""Local five-layer order, independent of bond-graph classification."""
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

a=1.1; d=a*np.sqrt(2/3); rho=a/np.sqrt(3.)
angles=np.arange(3)*(2*np.pi/3)
h=np.array([np.cos(angles),np.sin(angles),np.zeros(3)]).T*rho
z=np.array([0,0,d])
template=np.vstack([h-np.roll(h,1,0),np.roll(h,1,0)-h,h+z,h-z,-h+2*z,-h-2*z])
e=np.cos(np.deg2rad(12));e2=np.cos(np.deg2rad(15))
def unit(y):return y/np.linalg.norm(y,axis=-1,keepdims=True).clip(min=1e-12)
def polar(M):
 u,s,t=np.linalg.svd(M)
 u[:,:,-1]*=np.sign(np.linalg.det(u@t))[:,None]
 return u@t
def candidates(x):
 T=cKDTree(x)
 r,q=T.query(x,13,distance_upper_bound=1.35)
 k,l=np.triu_indices(12,1);k+=1;l+=1
 i,m=np.where(r[:,l]<1.35)
 p=x[q[i,k[m]]]-x[i];v=x[q[i,l[m]]]-x[i]
 sep=np.linalg.norm(p-v,axis=1)
 m=(sep>1.52)&(sep<2.07)&(np.linalg.norm(p+v,axis=1)>.83)
 p=p[m];v=v[m];i=i[m]
 n=unit(p-v);b=unit(np.cross(n,p+v));u=np.cross(b,n)
 R=np.stack((u,b,n),axis=1)
 # Broad provisional search. Need at least four of the other eight mirror/basal sites besides the generating pair.
 def fit(i,R,lim,K):
  y=x[i,None]+template[:K]@R
  dis,j=T.query(y,distance_upper_bound=lim)
  ok=dis<lim
  dx=x[j.clip(max=len(x)-1)]-x[i,None]
  return dis,ok,dx
 dis,ok,dx=fit(i,R,.39,12)
 m=(ok[:,:6].sum(1)>=3)&(ok[:,6:9].sum(1)>=2)&(ok[:,9:12].sum(1)>=2)
 i=i[m];R=polar(template[:12].T@(ok[m,:,None]*dx[m]))
 dis,ok,dx=fit(i,R,.34,18)
 R=polar(template.T@(ok[...,None]*dx))
 dis=T.query(x[i,None]+template@R,distance_upper_bound=.45)[0]
 return i,R,dis
def choose(choices,r=.27,m=2,three=False):
 i,R,dist=choices
 ok=dist<=r
 cond=(ok[:,:6].sum(1)>=(6 if m==3 else 4))&(ok[:,6:].reshape(-1,4,3).sum(-1)[:,:(2 if three else 4)]>=m).all(1)
 j=np.flatnonzero(cond)
 score=(dist[j,:12 if three else 18].clip(max=.45)**2).sum(1)
 j=j[np.argsort(score,kind='stable')]
 _,idx=np.unique(i[j],return_index=True);j=j[idx]
 return i[j],R[j]
def align(A,B,mode=1):
 ok=abs((A[:,2]*B[:,2]).sum(1))>=e
 if mode==0:return ok
 a=(h/rho@A)@(h/rho@B).transpose(0,2,1)*mode
 return ok&(a.max(1).min(1)>=e2)
def calibration():
 import csv
 r=np.random.default_rng(209061)
 rows=[]
 B=np.array([[1,0,0],[.5,np.sqrt(3)/2,0]])
 cells=np.stack(np.meshgrid(*([np.arange(-9,10)]*2)),axis=-1).reshape(-1,2)
 for seq,f in [('fcc',lambda j:j%3),('hcp',lambda j:j%2),('twin',lambda j:abs(j)%3)]:
  pts=[];layer=[]
  for k in range(-5,6):
   Q=(cells+f(k)/3)@B*a+[0,0,k*d]
   Q=Q[np.linalg.norm(Q[:,:2],axis=1)<5.3]
   pts.extend(Q);layer.extend([k]*len(Q))
  pts=np.array(pts);layer=np.array(layer)
  for s in [0,.035,.060]:
   x=(pts+r.normal(0,s,pts.shape))@Rotation.random(random_state=r).as_matrix()
   c=candidates(x)
   for rule,params in rules.items():
    i,R=choose(c,**params)
    true=(layer==0)&(np.linalg.norm(pts[:,:2],axis=1)<3.8)&(seq=='twin')
    rows.append(dict(geom=seq,noise=s,rule=rule,total=len(pts),target=sum(true),hit=sum(true[i]),on_plane=sum(layer[i]==0),off_plane=sum(layer[i]!=0),all_hits=len(i)))
 save('calibration.csv',rows)
def save(path,rows):
 import csv
 with open(path,'w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
rules=dict(five={},full=dict(m=3),wide=dict(r=.31),three=dict(three=True))
if __name__=='__main__':calibration()

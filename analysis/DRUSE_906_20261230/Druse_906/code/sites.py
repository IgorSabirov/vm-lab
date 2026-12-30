"""Follow the 12 identities adjacent to each tagged site. Sites are test points only."""
import csv
from measure import *
def markers(k,kind):
 xx=seed(0)
 hit=np.array([[0,0,0],[2,1,1],[-1,-1,2]])*.775
 mask=~np.any(np.linalg.norm(xx[:,None,:]-hit[None,:,:],axis=2)<1.e-6,axis=1)
 def transform(X):
  Y=X.copy();n=np.ones(3)/np.sqrt(3)
  if kind=='twin':
   lo=(Y@n)<-1e-8;Y[lo]=Y[lo]@(2*np.outer(n,n)-np.eye(3))
  return Y@base(k).T
 return transform(xx if kind=='perfect' else xx[mask]),transform(hit)
def walk():
 rows=[]
 for k,s,kind in product(range(4),'pm',['twin','vac','perfect']):
  tag=f'p{k}{s}_{kind}';X,H=markers(k,kind)
  x0,v0,x,v,n=loaded(tag)
  assert np.allclose(X,x0[:n])
  for m,h in enumerate(H):
   near=np.linalg.norm(X-h,axis=1);idx=np.where((near<1.25)&(near>.5))[0]
   A=np.vstack([X[idx].T,np.ones(len(idx))])
   alpha=np.linalg.lstsq(A,np.r_[h,1],rcond=None)[0]
   def test(y,j,label):
    c=alpha@y[j]
    fitX=np.column_stack([X[idx],np.ones(len(idx))])
    Y=y[j];pred=fitX@np.linalg.lstsq(fitX,Y,rcond=None)[0]
    rms=np.sqrt(np.mean(np.sum((Y-pred)**2,axis=1)))
    d=np.linalg.norm(y-c,axis=1)
    rows.append(dict(tag=tag,site=m,stage=label,neighbors=len(idx),rms=rms,nearest=d.min(),atoms_in_045=(d<.45).sum(),nearest_id=d.argmin(),intact=int(rms<=.2)))
   test(x0,idx,'initial');test(x,idx,'parent')
   if kind=='perfect':continue
   tr=np.load(path/(tag+'-ids.npz'));_,_,xb,_,_=loaded(tag+'-break')
   j=np.array([np.where(tr['pid']==a)[0][0]for a in idx])
   test(xb,j,'fracture')
   for r in [0,1]:
    take=tr['i'+str(r)]
    if np.isin(j,take).all():
     z,_,y,_,_=loaded(f'd{k}{s}_{kind}_{r}_raw')
     jj=np.array([np.where(take==b)[0][0]for b in j])
     test(y,jj,'child'+str(r))
 write('point.csv',rows)
 for cond in ['initial','parent','fracture','child']:
  for kind in ['twin','vac','perfect']:
   rr=[v for v in rows if v['tag'].endswith(kind) and v['stage'].startswith(cond)]
   print(cond,kind,len(rr),Counter((u['intact'],int(u['atoms_in_045'])) for u in rr))
if __name__=='__main__':walk()

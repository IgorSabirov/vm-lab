"""Test actual interfaces in new material, not just class counts. Cubic rotations factored out."""
from measure import *
def interface(x,n,A,c,U):
 # World coordinates for original points X: X @ A + c
 z=analyze(x); O=z['orientation'];f=z['class_id']==1;h=z['class_id']==2
 M=U@Rotation.from_rotvec(np.ones(3)*np.pi/np.sqrt(3)).as_matrix()
 norm=U@np.ones(3)/np.sqrt(3);z0=(x-c)@A.T@norm
 dA=np.full(len(x),100.);dB=dA.copy()
 dA[f]=orientation_hits(A@O[f],U);dB[f]=orientation_hits(A@O[f],M)
 fresh=np.arange(len(x))>=n
 out={}
 for d in [8,12,16]:
  a=(dA<d);b=(dB<d)
  out['A'+str(d)]=int(sum(fresh&a));out['B'+str(d)]=int(sum(fresh&b))
  link=h.copy()
  for ok in [a,b]:
   if any(ok):link&=cKDTree(x[ok]).query(x)[0]<1.35
   else:link[:]=False
  out['bridge'+str(d)]=int(sum(fresh&link))
  out['near'+str(d)]=int(sum(fresh&link&(np.abs(z0)<.55)))
  for ok in [a&fresh,b&fresh]:
   if any(ok):link&=cKDTree(x[ok]).query(x)[0]<1.35
   else:link[:]=False
  out['all3near'+str(d)]=int(sum(fresh&link&(np.abs(z0)<.55)))
 return out
def go():
 rows=[];links=[];morph=[];null=[]
 for k,s,kind in product(range(4),'pm',['vac','twin']):
  pt=f'p{k}{s}_{kind}';x0,_,x,_,n=loaded(pt);uu=base(k)
  A=fit(x0[:n],x[:n]);c=x[:n].mean(0)-x0[:n].mean(0)@A
  rows.append(dict(tag=pt,kind=kind,stage=1,**interface(x,n,A,c,uu)))
  ids=np.load(path/(pt+'-ids.npz'));pid=ids['pid']
  ga=analyze(x[pid])
  g1=ga['summary']['grains']
  for r in range(2):
   tg=f'd{k}{s}_{kind}_{r}_raw';z0,_,y,_,m=loaded(tg);ix=ids['i'+str(r)]
   q=x[pid[ix]]
   B=fit(q,y[:m]);d=y[:m].mean(0)-q.mean(0)@B
   rows.append(dict(tag=tg,kind=kind,stage=2,**interface(y,m,A@B,c@B+d,uu)))
   sel=comps(y)[0];assert np.isin(np.arange(m),sel).all()
   gb=analyze(y[sel]);g2=gb['summary']['grains'];new=sel>=m
   freshmask=new & (cKDTree(y[:m]).query(y[sel])[0]>1.4)
   for b in g2:
    ib=gb['grain_id']==b['id']
    for a in g1:
     ia=ga['grain_id'][ix]==a['id']
     angle=orientation_hits(B@np.array(b['axes'])[None],np.array(a['axes']))[0]
     links.append(dict(parent=pt,child=tg,g1=a['id'],g2=b['id'],n_parent=a['size'],n_fragment=int(sum(ia)),n_common=int(sum(ib[:m]&ia)),n_child=b['size'],fresh=int(sum(ib&new)),strict=int(sum(ib&freshmask)),angle=angle))
   ynew=y[sel[new]]
   # directional envelope of fresh material vs parent and fragment, registered by old IDs
   yp=ynew@B.T;ac=fit(z0[:m],y[:m]);yf=ynew@ac.T
   matrix=[('parent',x[pid],yp),('piece',z0[:m],yf)]
   rng=np.random.default_rng(522)
   for obj,old,cur in matrix:
    h0,_=shape(old);ht,_=shape(cur);t=qsim(h0,ht)
    phi=np.arccos(np.clip(axes@axes.T,-1,1)) if False else None
    # 48 independent rotations; common across samples
    rot=Rotation.random(48,random_state=905).as_matrix()
    # Evaluate the full rotated support, including each atom; no post-fit.
    rr=np.array([qsim(h0,shape(cur@u)[0])for u in rot])
    morph.append(dict(tag=tg,obj=obj,r=t,null_mean=rr.mean(),rank1=int(t>rr.max()),Nge=int(sum(rr>=t)),p=(1+sum(rr>=t))/49))
 write('interface.csv',rows);write('lineage.csv',links);write('envelope.csv',morph)
if __name__=='__main__':go()

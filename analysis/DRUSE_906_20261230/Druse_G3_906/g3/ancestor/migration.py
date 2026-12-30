"""Post-hoc check of neighboring parallel layers, separate from the fixed-plane criterion."""
from transmission import *
def run():
 info=np.load('frames.npz');U=info['raw_U'];o=info['raw_o']
 p=np.load('../data/raw.npz');X=p['x'];Z=analyze(X,min_size=8)
 rows=[];parallel=[];stored={}
 for sign in ('m','p'):
  tag='raw-042-010-'+sign
  ix=np.load('../cases/'+tag+'-ids.npz')['ix'];P=p['sel'][ix];x=X[ix];m=len(x)
  H=np.flatnonzero(np.isin(P,info['raw_centers']))
  Q=np.flatnonzero(np.isin(P,info['raw_fresh']))
  Y=dz(np.load('../cases/'+tag+'.npz')['x'][-1,ix])
  anchors={'FCC2':np.flatnonzero(Z['grain_id'][ix]==2),'shell':np.flatnonzero(cKDTree(x[Q]).query(x)[0]<1.40),'FCC1':np.flatnonzero(Z['grain_id'][ix]==1)}
  a=anchors['FCC2'];R,t,eb=reg(x[a],Y[a]);C=U@R;d=o@R+t
  start=Observe(Y,m)
  root=intersection(start.check(C,d)[0],H)
  old=cKDTree(Y[root]).query(Y)[0]<1.35
  vn=np.ones(3)/np.sqrt(3)
  for key in range(4):
   path=Path('../growth/'+tag+'_'+str(key)+'.npz')
   z=np.load(path);y=z['x'];j=z['j']
   if len(y)==2:
    with np.load('supplement.npz')as aux:
     y=np.concatenate([y[:1],aux[sign+str(key)],y[-1:]]);j=aux['j']
   for frame,step in zip(y,j):
    if (sign!='m' or key!=1)and step!=j[-1]:continue
    O=Observe(frame,m)
    for label,ii in anchors.items():
     if label!='FCC2'and step!=j[-1]:continue
     R,t,eb=reg(x[ii],Y[ii]);C=U@R;d=o@R+t
     B,v,eg=reg(Y[ii],O.Y[ii]);V=C@B;w=d@B+v
     h=(frame-w)@V.T@vn
     ridx=np.flatnonzero(np.isin(O.sel,root))
     good=ridx[O.fcc[ridx]];OO=V@O.s['orientation'][good]
     err=orientation_hits(OO,np.eye(3))
     if label=='FCC2'and sign=='m'and key==1:
      stored[str(step)+'_root']=root
      stored[str(step)+'_V']=V
      stored[str(step)+'_w']=w
     for delta in range(-3,4):
      offset=w+delta*(1.55/np.sqrt(3))*(vn@V)
      allctr,new,deep=O.check(V,offset,.35)
      near_ids=intersection(allctr,np.where(old)[0])
      link=stats(O,V,offset,near_ids,.35)
      if label=='FCC2'and sign=='m'and key==1:
       stored[str(step)+'_d'+str(delta)]=allctr
      clusters=cset(frame,allctr)
      cc=clusters[0]if len(clusters)else np.empty(0,int)
      now=cKDTree(frame[root]).query(frame[near_ids])[0]<1.35
      idx0=np.flatnonzero(np.isin(start.sel,near_ids))
      direct=cKDTree(frame[near_ids]).query(frame[root])[0]<1.35 if len(near_ids)else []
      rec=dict(sign=sign,bath=key,time=round(step*.24,4),shift=delta,source=label,break_rms=eb,rms=eg,
       former_G2_HCP=sum(O.hcp[ridx]),former_G2_FCC=len(good),max_FCC_error=max(err)if len(err)else '',
       original_height_mean=h[root].mean(),original_abs_max=np.max(np.abs(h[root])),
       all=len(allctr),all_height_mean=h[allctr].mean() if len(allctr)else '',all_cluster=len(cc),
       near=len(near_ids),near_former_FCC=sum(start.fcc[idx0]),near_still_adjacent=sum(now),old_still_adjacent=sum(direct),
       near_ids=joinids(near_ids),all_ids=joinids(allctr),**link)
      if label=='FCC2'and sign=='m'and key==1:rows.append(rec)
      if step==j[-1]:parallel.append(rec)
 wfile('migration.csv',rows);wfile('parallel.csv',parallel)
 np.savez('migrate_view.npz',**stored)
 for q in parallel:
  if q['all']and q['shift']:print(*[q[k]for k in ['source','sign','bath','shift','all','near','new','linked','cluster','deep_linked']])
if __name__=='__main__':run()

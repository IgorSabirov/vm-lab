"""Control of the transmitted twin boundary. All tested triplets are composed of atoms from this feed."""
from measure import *
def section(pts,n,ids,C,center,M):
 # Coordinates in seed frame. No fitting of the plane to the newly deposited atoms.
 x=(pts[ids]-center)@C.T@M
 z=analyze(x);a=z['class_id']==1;b=z['class_id']==2
 fresh=ids>=n; bulk=cKDTree(pts[:n]).query(pts[ids])[0]>1.40
 A=np.full(len(ids),120.)
 A[a]=orientation_hits(z['orientation'][a],np.eye(3))
 near=cKDTree(x).query_ball_tree(cKDTree(x),1.35)
 output=[]
 for j,axis in enumerate([[1,1,1],[-1,1,1],[1,-1,1],[1,1,-1]]):
  u=np.array(axis)/np.sqrt(3);B=np.full(len(ids),120.)
  B[a]=orientation_hits(z['orientation'][a],2*np.outer(u,u)-np.eye(3))
  h=x@u
  ok=A<12;mir=B<12
  stat=dict(plane=j,triples=0,sided=0,sidedStrict=0,allShell=0,band035=0,band075=0,opposite=0)
  hit=[]
  for i in np.where(b&fresh&(np.abs(h)<.751))[0]:
   nbr=np.array(near[i])
   aa=nbr[fresh[nbr]&ok[nbr]];bb=nbr[fresh[nbr]&mir[nbr]]
   if not len(aa)*len(bb):continue
   if abs(h[i])<.55:
    stat['triples']+=1
    if np.any(h[aa]<h[i]-.5) and np.any(h[bb]>h[i]+.5):stat['opposite']+=1
   aa=aa[h[aa]>h[i]+.50];bb=bb[h[bb]<h[i]-.50]
   if len(aa)*len(bb):
    if abs(h[i])<.75:stat['band075']+=1
    if abs(h[i])<.35:stat['band035']+=1
    if abs(h[i])<.55:
     stat['sided']+=1;hit.append(i)
     if bulk[i]:stat['sidedStrict']+=1
     if bulk[i] and bulk[aa].any() and bulk[bb].any():stat['allShell']+=1
  stat['cluster']=len(comps(x[hit],1.35)[0]) if hit else 0
  stat['new_ids']=' '.join(map(str,ids[hit]))
  output.append(stat)
 return output
def go(modes=('raw',)):
 rows=[]
 for k,s,kind in product(range(4),'pm',['vac','twin']):
  pt=f'p{k}{s}_{kind}';x0,_,x,_,n=loaded(pt);U=base(k)
  A=fit(x0[:n],x[:n]);c=x[:n].mean(0)-x0[:n].mean(0)@A
  ids=np.load(path/(pt+'-ids.npz'));pid=ids['pid']
  entries=[(pt,'base',x,n,pid,A,c)] if 'raw'in modes else []
  for r,mode in product(range(2),modes):
   tg=f'd{k}{s}_{kind}_{r}_{mode}';z0,_,y,_,m=loaded(tg);ix=ids['i'+str(r)]
   q=x[pid[ix]]
   B=fit(q,y[:m]);d=y[:m].mean(0)-q.mean(0)@B
   entries.append((tg,mode,y,m,comps(y)[0],A@B,c@B+d))
  for nm,mode,z,ns,sel,M,cen in entries:
   for a in section(z,ns,sel,M,cen,U):
    rows.append(dict(tag=nm,kind=kind,mode=mode,**a))
 write('plane_'+modes[0]+'.csv',rows)
 for k,mode in product(['twin','vac'],sorted(set(r['mode'] for r in rows))):
  rr=[r for r in rows if r['plane']==0 and r['mode']==mode and r['kind']==k]
  print(k,mode,len(rr),[(q,sum(r[q]for r in rr),sum(r[q]>0 for r in rr),sum(r[q]>=3 for r in rr))for q in ['triples','sided','sidedStrict','allShell','cluster','opposite']])
if __name__=='__main__':go(tuple(sys.argv[1:]) or ('raw',))

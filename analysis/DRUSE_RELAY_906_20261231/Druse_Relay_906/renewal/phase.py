from depth import *
def phase(A,B,E):
 p,q=np.intersect1d(A.ids,B.ids,return_indices=True)[1:]
 U=E.U; o=B.x[q].mean(0)-A.x[p].mean(0)@U
 X=A.x[A.i]@U+o
 R=A.R@U
 Y=B.x[B.i]
 a,b=np.indices((len(X),len(Y))).reshape(2,-1)
 fit=align(R[a],B.R[b])
 a,b=a[fit],b[fit]
 H=((Y[b]-X[a])*R[a,2]).sum(1)
 hits=np.zeros((len(Y),3),bool)
 delta=Y[b]-X[a]
 who=np.full(len(Y),-1,int)
 dist=np.full((len(Y),3),np.inf)
 gap=np.full(len(Y),np.inf)
 for m,z in enumerate([0,3*d,-3*d]):
  ii=np.flatnonzero(abs(H-z)<=.55)
  hits[b[ii],m]=True
  if m or not len(ii):continue
  # Unique nearest donor for this orientation and layer. Ties follow local site order.
  ii=ii[np.argsort(np.linalg.norm(delta[ii],axis=1),kind='stable')]
  ii=ii[np.unique(b[ii],return_index=True)[1]]
  j,k=a[ii],b[ii];who[k]=j;gap[k]=H[ii]
  local=(delta[ii,None]@R[j].transpose(0,2,1))[:,0,:2]
  B2=h[:2,:2]-h[2,:2]
  shifts=np.array([(x,y) for x in (-1,0,1) for y in (-1,0,1)])
  for m,z in enumerate([np.zeros(2),h[0,:2],-h[0,:2]]):
   vec=local-z
   frac=vec@np.linalg.inv(B2)
   places=(np.rint(frac)[:,None]+shifts)@B2
   dist[k,m]=np.linalg.norm(places-vec[:,None],axis=-1).min(1)
 return hits,dist,who,gap
def main():
 raw=np.load('states.npz');ords=np.load('orders.npz')
 rows=[];W=[]
 for s,tag in jobs:
  F=planes(raw,ords,s,tag)
  for g in range(1,8):
   A,B=F[2*g-1:2*g+1];E=edge(A,B)
   masks,index,D,occ,D0=assess(B,g,g+1)
   hits,dist,who,gap=phase(A,B,E)
   for criterion in ['single19','young','all19_far']:
    use=masks[criterion]
    valid=use&hits[:,0]
    cid=dist[valid].argmin(1)
    counts=np.bincount(cid,minlength=3)
    rows.append(dict(s=s,tag=tag,g=g,k=g+1,criterion=criterion,parents=len(A.i),targets=use.sum(),plane=valid.sum(),plus=hits[use,1].sum(),minus=hits[use,2].sum(),A=counts[0],B=counts[1],C=counts[2],rms=E.rms))
   for i in np.where(masks['young']&hits[:,0])[0]:
    W.append(dict(s=s,tag=tag,g=g,k=g+1,target=B.ids[B.i[i]],donor=A.ids[A.i[who[i]]],n_sites=1+sum(occ[i]),gap=gap[i],A=dist[i,0],B=dist[i,1],C=dist[i,2],closest='ABC'[int(dist[i].argmin())],d_old=D[i].min()))
 save('phase.csv',rows)
 if W:save('phase_witness.csv',W)
if __name__=='__main__':main()

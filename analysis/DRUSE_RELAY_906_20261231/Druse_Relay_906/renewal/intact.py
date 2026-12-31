"""Post-hoc full-site identity graph for controls and successful transfers."""
from depth import *
from collections import defaultdict
def full(A):
 D,I=cKDTree(A.x).query(A.x[A.i,None]+template@A.R)
 assert (D<=.27).all()
 idx=A.ids[I]
 return np.column_stack([np.sort(idx[:,:6],1),*(np.sort(idx[:,6+3*t:9+3*t],1) for t in range(4))])
def check(A,B,E):
 a,b=np.intersect1d(A.ids[A.i],B.ids[B.i],return_indices=True)[1:]
 fit=align(A.R[a]@E.U,B.R[b])
 same=((A.R[a,2]@E.U)*B.R[b,2]).sum(1)>0
 # Reverse the ±1 and ±2 layer order simultaneously, preserving the central layer.
 rev=[*range(6),9,10,11,6,7,8,15,16,17,12,13,14]
 target=np.where(same[:,None],B.sets[b],B.sets[b][:,rev])
 good=fit&(A.sets[a]==target).all(1)
 ids=A.ids[A.i[a[good]]]
 p=A.labels[a[good]];q=B.labels[b[good]]
 pairs=np.zeros((A.n,B.n),int);np.add.at(pairs,(p,q),1)
 return S(A=A,B=B,pairs=pairs,i=p,j=q,ids=ids)
def main():
 raw=np.load('states.npz');orders=np.load('orders.npz')
 rows=[];cert=[];detail=[]
 for s,tag in jobs:
  F=[]
  for j in range(16):
   p=f'{s}_{tag}_{j}';rule='full'
   st=S(x=raw[p+'x'],ids=raw[p+'id'],i=orders[p+rule+'i'],R=orders[p+rule+'R'],old=int(raw[p+'oldest']),D=orders[p+'D'])
   f=components(st);f.sets=full(f)
   F.append(f)
  E=[check(A,B,edge(A,B)) for A,B in zip(F,F[1:])]
  for g in range(1,8):
   k=next((q for q in range(g+1,9) if F[2*q-2].old>g),None)
   if k is None:continue
   st=2*g-2;dest=2*k-2;score,P=bottleneck(F[st],E[st:dest])[-1]
   best=score.max(initial=0)
   row=dict(s=s,tag=tag,g=g,k=k,bottleneck=best,reachable=(score[F[dest].labels]>0).sum())
   rows.append(row)
   if best==0:continue
   path=P[score.argmax()]
   for j,u in enumerate(path,st):
    f=F[j];sel=np.flatnonzero(f.labels==u)
    center=f.ids[f.i[sel]]
    atoms=np.unique(np.r_[center,f.sets[sel].ravel()])
    old=f.ids//10000<=g
    previous=np.array([]) if j==st else E[j-1].ids[(E[j-1].i==path[j-st-1])&(E[j-1].j==u)]
    following=np.array([]) if j==dest else E[j].ids[(E[j].i==u)&(E[j].j==path[j-st+1])]
    same=np.intersect1d(previous,following)
    cert.append(dict(**row,j=j,comp=u,n_center=len(sel),n_local=len(atoms),n_old_local=sum(atoms//10000<=g),n_old_frame=sum(old),before=len(previous),after=len(following),both=len(same),centers=' '.join(map(str,center)),to_next=' '.join(map(str,following))))
    for a in sel:
     detail.append(dict(s=s,tag=tag,g=g,k=k,j=j,comp=u,center=f.ids[f.i[a]],sites=' '.join(map(str,f.sets[a]))))
 save('intact.csv',rows)
 if cert:save('intact_path.csv',cert);save('intact_sites.csv',detail)
if __name__=='__main__':main()

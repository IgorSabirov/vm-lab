from depth import *
def transform(A,B,seed=False):
 ids,p,q=np.intersect1d(A.ids,B.ids,return_indices=True)
 if seed:p,q=p[ids<10000],q[ids<10000]
 a,b=A.x[p],B.x[q]
 u=a.mean(0);v=b.mean(0)
 U=polar(((a-u).T@(b-v))[None])[0]
 return U,v-u@U,len(p)
def main():
 raw=np.load('states.npz');ords=np.load('orders.npz')
 F={(s,tag):planes(raw,ords,s,tag) for s,tag in jobs}
 rows=[]
 for s,tag in jobs:
  Q=F[s,tag]
  k=next((j for j in range(2,9) if Q[2*j-2].old>1),None)
  if k is None:continue
  end=2*k-2;B=Q[end]
  for donor in [tag,tag[0]+('m' if tag[1]=='p' else 'p')]:
   A=F[s,donor][0]
   if donor==tag:U=np.eye(3);o=np.zeros(3);count=sum(A.ids<10000)
   else:U,o,count=transform(A,Q[0],True)
   assert count>=3
   for j in range(end):
    T,v,_=transform(Q[j],Q[j+1]);U=U@T;o=o@T+v
   X=A.x[A.i]@U+o;R=A.R@U
   Y=B.x[B.i]
   i,j=np.indices((len(X),len(Y))).reshape(2,-1)
   good=align(R[i],B.R[j])
   gap=abs(((X[i]-Y[j])*R[i,2]).sum(1))
   ok=good&(gap<=.55)
   rows.append(dict(s=s,tag=tag,k=k,donor=donor,own=int(donor==tag),seed=count,nsource=len(X),ntarget=len(Y),hits=len(set(j[ok])),pairs=ok.sum(),score=ok.sum()/max(1,len(X)*len(Y)),fraction=len(set(j[ok]))/max(1,len(Y))))
 save('endpoints.csv',rows)
if __name__=='__main__':main()

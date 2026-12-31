from depth import *
from collections import defaultdict
def indexed(A):
 R=A.R
 dis,q=cKDTree(A.x).query(A.x[A.i,None]+template@R)
 valid=dis<=.27
 idx=np.column_stack((A.i,q))
 ok=np.column_stack((np.ones(len(q),bool),valid))
 sites=np.repeat([0,1,-1,2,-2],[7,3,3,3,3])
 center,k=np.nonzero(ok)
 ids=A.ids[idx[center,k]]
 u=np.argsort(ids)
 return ids[u],center[u],sites[k[u]]
def symlink(A,B,U,mode):
 I,i,s=A.idx;J,j,t=B.idx
 lo=np.searchsorted(J,I);hi=np.searchsorted(J,I,side='right')
 a=np.repeat(np.arange(len(i)),hi-lo)
 b=np.arange(len(a))+np.repeat(lo-np.cumsum(hi-lo)+(hi-lo),hi-lo)
 assert np.array_equal(I[a],J[b])
 p=A.R[i[a]]@U;q=B.R[j[b]]
 sig=np.where((p[:,2]*q[:,2]).sum(1)<0,-1,1)
 ok=(s[a]*sig==t[b])&align(p,q,mode)
 a=a[ok];b=b[ok]
 hits=defaultdict(dict)
 # Canonical side for a connected domain. Correct for local normal flips.
 roots=np.unique(A.labels,return_index=True)[1]
 labels=A.labels[i[a]]
 orient=(A.R[roots[labels],2]*A.R[i[a],2]).sum(1)
 for k,r,x,y in zip(labels,B.labels[j[b]],I[a],s[a]*np.sign(orient)):
  hits[k,r][x]=int(y)
 pairs=np.zeros((A.n,B.n),int);dual=np.zeros_like(pairs)
 for uv,z in hits.items():
  pairs[uv]=len(z)
  if len(set(np.sign(list(z.values()))))==3:dual[uv]=len(z)
 return S(A=A,B=B,pairs=pairs,contacts=hits),S(A=A,B=B,pairs=dual,contacts=hits)
def main():
 raw=np.load('states.npz');ords=np.load('orders.npz')
 rows=[];wit=[]
 for s,tag in jobs:
  F=planes(raw,ords,s,tag)
  for f in F:f.idx=indexed(f)
  for mode in [1,-1]:
   edges=[symlink(A,B,edge(A,B,mode).U,mode) for A,B in zip(F,F[1:])]
   for test in [0,1]:
    T=[e[test] for e in edges]
    for g in range(1,8):
     st=2*g-2; H=bottleneck(F[st],T[st:])
     k=next((q for q in range(g+1,9) if F[2*q-2].old>g),None)
     last=max([st+r for r,(v,p) in enumerate(H) if v.max(initial=0)>0],default=-1)
     row=dict(s=s,tag=tag,mode=mode,dual=test,g=g,k=k or '',last=last,n_initial=len(F[st].i),n_final='',bottleneck='',D_final='')
     if k is not None:
      dest=2*k-2; f=F[dest];score,P=H[dest-st]
      live=score[f.labels]>0;best=score.max(initial=0)
      row.update(n_final=live.sum(),bottleneck=best,D_final=len(np.intersect1d(f.i[live],f.D)))
      if best>0:
       path=P[score.argmax()]
       for j,(u,v) in enumerate(zip(path,path[1:]),st):
        ed=T[j];c=ed.contacts[u,v]
        wit.append(dict(s=s,tag=tag,mode=mode,dual=test,g=g,k=k,j=j,src=u,dst=v,n_bridge=len(c),bottleneck=best,bridge_layer=' '.join(f'{id_}:{layer}' for id_,layer in sorted(c.items()))))
     rows.append(row)
 save('support.csv',rows)
 if wit:save('support_witness.csv',wit)
if __name__=='__main__':main()

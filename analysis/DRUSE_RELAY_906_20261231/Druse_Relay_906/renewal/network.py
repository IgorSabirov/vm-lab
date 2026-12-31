from layers import *
from measure import jobs
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from types import SimpleNamespace as S
import csv,sys
def components(state,az=True):
 x=state.x[state.i];R=state.R
 i,j=cKDTree(x).query_pairs(1.35,output_type='ndarray').T
 h=x[i]-x[j]
 hit=align(R[i],R[j],1 if az else 0)&(abs((R[i,2]*h).sum(-1))<=.55)&(abs((R[j,2]*h).sum(-1))<=.55)
 A=coo_matrix((np.ones(sum(hit)),(i[hit],j[hit])),shape=(len(x),len(x)))
 n,labels=connected_components(A,directed=False)
 L=np.full(len(state.x),-1,int)
 L[state.i]=np.arange(len(x))
 return S(**vars(state),labels=labels,n=n,L=L)
def edge(A,B,mode=1):
 ids,p,q=np.intersect1d(A.ids,B.ids,return_indices=True)
 a=A.x[p];b=B.x[q]
 U=polar(((a-a.mean(0)).T@(b-b.mean(0)))[None])[0]
 e=np.sqrt(np.mean(np.linalg.norm((a-a.mean(0))@U-(b-b.mean(0)),axis=1)**2))
 oa=A.L[p];ob=B.L[q]
 l=np.flatnonzero((oa>=0)&(ob>=0))
 keep=l[align(A.R[oa[l]]@U,B.R[ob[l]],mode)]
 pairs=np.zeros((A.n,B.n),int)
 i=A.labels[oa[keep]];j=B.labels[ob[keep]]
 np.add.at(pairs,(i,j),1)
 return S(A=A,B=B,i=i,j=j,ids=ids[keep],pairs=pairs,U=U,rms=e,oa=oa,ob=ob,n=len(ids))
def bottleneck(root,edges):
 n=root.n
 path=[[i] for i in range(n)]
 score=np.full(n,100000,int)
 res=[(score,path)]
 for e_ in edges:
  out=np.zeros(e_.B.n,int);P=[[] for _ in out]
  if len(score):
   val=np.minimum(score[:,None],e_.pairs)
   out=val.max(0)
   for j in np.flatnonzero(out):
    P[j]=path[val[:,j].argmax()]+[j]
  score,path=out,P
  res.append((out,P))
 return res
def joined(A,idx,r):return ' '.join(map(str,A.ids[A.i[A.labels==idx]]))
def analyze(s,tag,raw,orders):
 results=[];trace=[];cert=[];steps=[];perm=[]
 for rule in rules:
  states=[]
  for j in range(16):
   p=f'{s}_{tag}_{j}'
   st=S(x=raw[p+'x'],ids=raw[p+'id'],i=orders[p+rule+'i'],R=orders[p+rule+'R'],old=int(raw[p+'oldest']),D=orders[p+'D'])
   states.append(st)
  for mode in [1,0,-1]:
   frames=[components(st,mode!=0) for st in states]
   edges=[edge(A,B,mode) for A,B in zip(frames,frames[1:])]
   for j,E in enumerate(edges):
    steps.append(dict(s=s,tag=tag,rule=rule,mode=mode,j=j,src=len(E.A.i),dst=len(E.B.i),common_ids=E.n,rms=E.rms,matched=len(E.ids),max_shared=E.pairs.max(initial=0)))
   for g in range(1,8):
    key=dict(s=s,tag=tag,rule=rule,mode=mode,g=g)
    st=2*g-2;root=frames[st]
    k=next((q for q in range(g+1,9) if frames[2*q-2].old>g),None)
    hist=bottleneck(root,edges[st:])
    last=-1
    for j,(score,P) in enumerate(hist,st):
     a=frames[j];ok=np.flatnonzero(score>0)
     live=np.isin(a.labels,ok)
     if live.any():last=j
     if mode==1:
      trace.append(dict(**key,j=j,ncenters=len(a.i),live_centers=live.sum(),live_comp=len(ok),bottleneck=score.max(initial=0) if j!=st else '',oldest=a.old,common_D=len(np.intersect1d(a.i[live],a.D)),live_new=sum(a.ids[a.i[live]]//10000>g)))
    row=dict(**key,n_initial=len(root.i),k=k or '',last_j=last,first_gap_j=last+1 if 0<=last<15 else ('absent' if last<0 else ''),bottleneck='',end_centers='',end_D='',end_live='',end_live_D='',end_live_3='')
    if k is not None:
     dest=2*k-2;f=frames[dest];score,P=hist[dest-st];best=score.max(initial=0)
     live=score[f.labels]>0
     row.update(bottleneck=best,end_centers=len(f.i),end_D=len(f.D),end_live=live.sum(),end_live_D=len(np.intersect1d(f.i[live],f.D)),end_live_3=sum(score[f.labels]>=3))
     if best>0 and mode==1:
      path=P[score.argmax()]
      for j,(u,v) in enumerate(zip(path,path[1:]),st):
       E=edges[j]
       common=E.ids[(E.i==u)&(E.j==v)]
       assert len(common)>=best
       cert.append(dict(**key,k=k,bottleneck=best,j=j,src=u,dst=v,n_bridge=len(common),src_ids=joined(E.A,u,0),bridge_ids=' '.join(map(str,common)),dst_ids=joined(E.B,v,0)))
    results.append(row)
   if rule=='five' and mode==1:
    perm+=permutation(s,tag,frames,edges)
 return results,trace,cert,steps,perm
# Shuffle actual atom correspondence between stages, keeping registration, geometry,
# components, and common-ID membership fixed. Each edge has an independent permutation.
def permutation(s,tag,F,edges,B=256):
 rng=np.random.default_rng(39061+jobs.index((s,tag)))
 targets={g:next((q for q in range(g+1,9) if F[2*q-2].old>g),None) for g in range(1,8)}
 out=[]
 for b in range(B):
  rnd=[]
  for E in edges:
   oa=E.oa;ob=rng.permutation(E.ob)
   k=np.flatnonzero((oa>=0)&(ob>=0))
   l=k[align(E.A.R[oa[k]]@E.U,E.B.R[ob[k]])]
   i=E.A.labels[oa[l]];j=E.B.labels[ob[l]]
   pairs=np.zeros((E.A.n,E.B.n),int);np.add.at(pairs,(i,j),1)
   rnd.append(S(A=E.A,B=E.B,pairs=pairs))
  for g,k in targets.items():
   if k is None:continue
   st=2*g-2;dest=2*k-2
   score=np.full(F[st].n,100000,int)
   for ed in rnd[st:dest]:
    score=np.minimum(score[:,None],ed.pairs).max(0,initial=0)
   out.append(dict(s=s,tag=tag,b=b,g=g,k=k,bottleneck=score.max(initial=0)))
 return out
def main():
 raw=np.load('states.npz');ords=np.load('orders.npz')
 agg=[[] for _ in range(5)]
 for s,tag in jobs:
  rec=analyze(s,tag,raw,ords)
  for rows,q in zip(agg,rec):rows+=q
  print(s,tag,flush=True)
 for name,rows in zip(['paths','reach','witness','edges','shuffle'],agg):
  if rows:save(name+'.csv',rows)
if __name__=='__main__':main()

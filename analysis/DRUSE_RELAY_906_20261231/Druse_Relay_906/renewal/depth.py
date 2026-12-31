from network import *
def planes(raw,orders,s,tag):
 frames=[]
 for j in range(16):
  p=f'{s}_{tag}_{j}';rule='five'
  st=S(x=raw[p+'x'],ids=raw[p+'id'],i=orders[p+rule+'i'],R=orders[p+rule+'R'],old=int(raw[p+'oldest']),D=orders[p+'D'])
  if j%2==0:
   st.outer=raw[p+'outside'];st.outer_ids=raw[p+'oid']
  frames.append(components(st))
 return frames
def assess(A,g,k):
 centers=A.x[A.i];T=cKDTree(A.x)
 y=centers[:,None]+template@A.R
 dis,nn=T.query(y)
 occupied=dis<=.27
 slots=np.where(occupied,nn,A.i[:,None])
 idx=np.column_stack((A.i,slots))
 births=A.ids[idx]//10000
 young=(births>g).all(1)
 assert (occupied[:,:6].sum(1)>=4).all() and (occupied[:,6:].reshape(-1,4,3).sum(2)>=2).all()
 old=np.vstack((A.x[A.ids//10000<=g],A.outer[A.outer_ids//10000<=g]))
 D=cKDTree(old).query(A.x)[0][idx]
 D0=cKDTree(np.vstack((A.x[A.ids//10000<k],A.outer[A.outer_ids//10000<k]))).query(A.x)[0][idx]
 masks={'young':young,'young19':young&occupied.all(1),'center_far':young&(D[:,0]>2.3),'all_far':young&(D.min(1)>2.3),'all19_far':occupied.all(1)&(D.min(1)>2.3),'single19':occupied.all(1)&(births==k).all(1),'single19_far':occupied.all(1)&(births==k).all(1)&(D0.min(1)>2.3)}
 return masks,idx,D,occupied,D0
def main():
 raw=np.load('states.npz');ords=np.load('orders.npz')
 rows=[];wit=[]
 for s,tag in jobs:
  F=planes(raw,ords,s,tag)
  for mode in [1,-1]:
   edges=[edge(A,B,mode) for A,B in zip(F,F[1:])]
   for g in range(1,8):
    st=2*g-2; H=bottleneck(F[st],edges[st:])
    for k in range(g+1,9):
     dest=2*k-2;f=F[dest];score,P=H[dest-st]
     L=score[f.labels]
     masks,index,dist,oc,D0=assess(f,g,k)
     for cutoff in [1,3]:
      live=L>=cutoff
      key=dict(s=s,tag=tag,mode=mode,g=g,k=k,min_bridge=cutoff)
      row=dict(**key,n=int(live.sum()),old_all=f.old,body_renewed=int(f.old>g))
      for n,m in masks.items():row[n]=int((live&m).sum())
      rows.append(row)
      if mode==1 and cutoff==1:
       for i in np.where(live&masks['young'])[0]:
        a=f.labels[i]
        wit.append(dict(**key,center=f.ids[f.i[i]],n=int(oc[i].sum()+1),bridge=score[a],comp=a,plane=' '.join(map(str,P[a])),ids=' '.join(map(str,f.ids[index[i,np.r_[True,oc[i]]]])),d_center=dist[i,0],d_all=dist[i].min(),d_latest=D0[i].min()))
 save('depth.csv',rows)
 if wit:save('depth_witness.csv',wit)
if __name__=='__main__':main()

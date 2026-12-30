"""Distances from the measured (111) plane and neighboring planes of V0− B under V→−V, bath 1."""
from transmission import *
def run():
 info=np.load('frames.npz');U=info['raw_U'];o=info['raw_o']
 p=np.load('../data/raw.npz');X=p['x'];Z=analyze(X,min_size=8)
 tag='raw-042-010-m'
 ix=np.load('../cases/'+tag+'-ids.npz')['ix'];P=p['sel'][ix];x=X[ix];m=len(x)
 H=np.flatnonzero(np.isin(P,info['raw_centers']))
 Q=np.flatnonzero(np.isin(P,info['raw_fresh']))
 z=np.load('fine_x.npz');Y=z['x'][0,:m]
 a=np.flatnonzero(Z['grain_id'][ix]==2)
 R,t,eb=reg(x[a],Y[a]);C=U@R;d=o@R+t
 start=Observe(Y,m)
 root=intersection(start.check(C,d)[0],H)
 old=cKDTree(Y[root]).query(Y)[0]<1.35
 vn=np.ones(3)/np.sqrt(3);step=1.55/np.sqrt(3)
 h0=(Y-d)@C.T@vn
 above=np.flatnonzero(old & (h0>.5));below=np.flatnonzero(old & (h0<-.5))
 border=np.flatnonzero(old & (abs(h0)<.5))
 idx0=np.sort(cKDTree(Y).query(Y[root],13)[1][:,1:],axis=1)
 rows=[];tape={'root':root,'s2':intersection(root,Q),'above':above,'below':below,'mid':border,'a':a,'j':z['j']}
 for frame,j in zip(z['x'],z['j']):
  O=Observe(frame,m)
  B,v,eg=reg(Y[a],O.Y[a]);V=C@B;w=d@B+v
  h=(frame-w)@V.T@vn
  ridx=np.flatnonzero(np.isin(O.sel,root))
  good=ridx[O.fcc[ridx]];OO=V@O.s['orientation'][good];err=orientation_hits(OO,np.eye(3))
  idx1=np.sort(cKDTree(frame).query(frame[root],13)[1][:,1:],axis=1)
  contacts=sum(len(intersection(k1,k2)) for k1,k2 in zip(idx0,idx1))
  src=(Y-d)@C.T;dst=(frame[:m]-w)@V.T;disp=dst-src
  norm=lambda d:np.linalg.norm(d-(d@vn)*vn)
  av=lambda g:disp[g].mean(0)
  def pdiff(g,h):return norm(av(g)-av(h))
  row=dict(step=j,time=round(.24*j,4),rms=eg,root_HCP=sum(O.hcp[ridx]),root_FCC=len(good),max_FCC_error=max(err)if len(err)else '',contacts=contacts,
           old_abs_max=max(abs(h[root])),old_mean=h[root].mean(),below_mean=h[below].mean(),
           shift_up_lo=pdiff(above,below),shift_up_root=pdiff(above,root),shift_root_lo=pdiff(root,below))
  tape[str(j)+'_V']=V;tape[str(j)+'_w']=w
  tape[str(j)+'_hcp']=O.sel[ridx[O.hcp[ridx]]]
  tape[str(j)+'_fcc']=O.sel[good]
  for delta,name in [(0,'orig'),(-1,'next')]:
   offset=w+delta*step*(vn@V)
   allctr,new,deep=O.check(V,offset,.35)
   near_ids=intersection(allctr,np.where(old)[0])
   adj=cKDTree(frame[root]).query(frame[near_ids])[0]<1.35
   link=stats(O,V,offset,near_ids,.35)
   tape[str(j)+'_'+name]=allctr;tape[str(j)+'_'+name+'_new']=new;tape[str(j)+'_'+name+'_deep']=deep
   ct=cset(frame,allctr)
   row.update({name+'_'+k:v for k,v in dict(count=len(allctr),largest=len(ct[0])if ct else 0,near=len(near_ids),near_still=sum(adj),direct=int(sum(cKDTree(frame[allctr]).query(frame[root])[0]<1.35))if len(allctr)else 0,all_ids=joinids(allctr),**link).items()})
  rows.append(row)
 wfile('fine.csv',rows)
 np.savez_compressed('fine_ids.npz',**tape)
if __name__=='__main__':run()

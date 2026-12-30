"""Post-hoc geometric test of one-layer shear. No reference vector in the MD.
Use the two adjacent shells BEFORE G3 and the 16 previously assigned FCC2 atoms, present for both signs.
"""
from transmission import *
def run():
 info=np.load('frames.npz');U=info['raw_U'];o=info['raw_o']
 p=np.load('../data/raw.npz');X=p['x'];Z=analyze(X,min_size=8)
 tag='raw-042-010-'
 rows=[];controls=[];q=np.load('fine_x.npz')
 for sign in 'mp':
  ix=np.load('../cases/'+tag+sign+'-ids.npz')['ix'];P=p['sel'][ix];x=X[ix];m=len(x)
  H=np.flatnonzero(np.isin(P,info['raw_centers']))
  a=np.flatnonzero(Z['grain_id'][ix]==2);vn=np.ones(3)/np.sqrt(3)
  Y=dz(np.load('../cases/'+tag+sign+'.npz')['x'][-1,ix])
  R,t,eb=reg(x[a],Y[a]);C=U@R;d=o@R+t
  start=Observe(Y,m)
  root=intersection(start.check(C,d)[0],H);old=cKDTree(Y[root]).query(Y)[0]<1.35
  src=(Y-d)@C.T;h0=src@vn
  above=np.flatnonzero(old & (h0>.5));below=np.flatnonzero(old & (h0<-.5))
  axes=(np.eye(3)*3-1)/np.sqrt(6)
  for b in range(4):
   series='m'==sign and b==1
   snap=np.load('../growth/'+tag+sign+'_'+str(b)+'.npz')
   frames=q['x']if series else snap['x'][-1:];js=q['j']if series else snap['j'][-1:]
   for frame,j in zip(frames,js):
    B,v,eg=reg(Y[a],frame[a]);V=C@B;w=d@B+v
    dst=(frame[:m]-w)@V.T;disp=dst-src
    av=lambda g:disp[g].mean(0)
    dv=av(root)-av(below);dv-=dv.mean()
    up=av(above)-av(root);up-=up.mean()
    norm=np.linalg.norm(dv)
    direction='';ang=''
    if norm>1e-8:
     z=axes@(dv/norm)
     k=int(np.argmax(abs(z)))
     direction=np.rint(axes[k]*np.sqrt(6)*np.sign(z[k])).astype(int)
     direction=' '.join(map(str,direction))
     ang=np.degrees(np.arccos(np.clip(abs(z[k]),-1,1)))
    rec=dict(sign=sign,bath=b,j=int(j),time=round(.24*j,4),n_root=len(root),n_lower=len(below),n_upper=len(above),break_rms=eb,rms=eg,
     root_avg=(dst[root]@vn).mean(),lower_avg=(dst[below]@vn).mean(),dx=dv[0],dy=dv[1],dz=dv[2],norm=norm,
     upper_root_norm=np.linalg.norm(up),direction=direction,angle_deg=ang,ratio=norm/(1.55/np.sqrt(6)),root=joinids(root),lower=joinids(below),upper=joinids(above))
    if series:rows.append(rec)
    if j==js[-1]:controls.append(rec)
 wfile('slip.csv',rows);wfile('slip_controls.csv',controls)
 for u in controls:print(*(u[k]for k in ('sign','bath','n_root','n_lower','rms','norm','upper_root_norm','direction','angle_deg','ratio')))
if __name__=='__main__':run()
def registration():
 q=np.load('fine_x.npz');ids=np.load('fine_ids.npz');root=ids['root'];low=ids['below'];up=ids['above'];mid=ids['mid'];core=ids['a']
 m=int(np.load('../growth/raw-042-010-m_1.npz')['old'])
 Y=q['x'][0,:m];T=q['x'][-1];C=ids['0_V'];d=ids['0_w'];O=Observe(T,m)
 vn=np.ones(3)/np.sqrt(3);src=(Y-d)@C.T
 rows=[]
 for name,ix in [('seven',root),('lower',low),('upper',up),('middle',mid),('FCC2',core),('upper+lower',np.r_[up,low]),('seven+upper+lower',np.r_[root,up,low])]:
  B,v,r=reg(Y[ix],T[ix]);V=C@B;w=d@B+v;dst=(T[:m]-w)@V.T
  u=dst-src;delta=u[root].mean(0)-u[low].mean(0);delta-=delta.mean()
  offset=w-1.55/np.sqrt(3)*vn@V
  qa=O.check(V,offset,.35)
  sm=stats(O,V,offset,low,.35)
  rows.append(dict(source=name,n=len(ix),rms=r,slip=np.linalg.norm(delta),angle=np.degrees(np.arccos(delta@np.array([-1,2,-1])/np.sqrt(6)/np.linalg.norm(delta))),centers=len(qa[0]),**sm))
 wfile('frame_sensitivity.csv',rows)
if __name__=='__main__':registration()

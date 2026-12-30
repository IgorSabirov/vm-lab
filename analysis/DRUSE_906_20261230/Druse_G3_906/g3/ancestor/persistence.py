"""Resample the G3 growth series. Root identities and local registration chosen on G2 alone."""
from transmission import *
def main():
 info=np.load('frames.npz');U=info['raw_U'];o=info['raw_o']
 p=np.load('../data/raw.npz')
 X=p['x'];Z=analyze(X,min_size=8)
 rec=[];saves={}
 for sign in ('p','m'):
  tag='raw-042-010-'+sign
  ix=np.load('../cases/'+tag+'-ids.npz')['ix']
  P=p['sel'][ix]
  x=X[ix];m=len(x)
  H=np.flatnonzero(np.isin(P,info['raw_centers']))
  Q=np.flatnonzero(np.isin(P,info['raw_fresh']))
  z=np.load('../cases/'+tag+'.npz');Y=dz(z['x'][-1,ix])
  S=Observe(Y,m)
  a=np.flatnonzero(cKDTree(x[Q]).query(x)[0]<1.40)
  R,t,eb=reg(x[a],Y[a]);C=U@R;d=o@R+t
  hits=S.check(C,d)[0]
  root=intersection(hits,H);strong=intersection(root,Q)
  prior=cKDTree(Y).query(Y[root],13)[1][:,1:]
  for key in range(4):
   path=Path('../growth/'+tag+'_'+str(key)+'.npz')
   z=np.load(path)
   y=z['x'];j=z['j']
   if len(y)==2:
    with np.load('supplement.npz')as aux:
     y=np.concatenate([y[:1],aux[sign+str(key)],y[-1:]]);j=aux['j']
   assert len(y)==len(j)==12
   saves[sign+str(key)]=y[1:-1];saves['j']=j
   for frame,moment in zip(y,j):
    O=Observe(frame,m)
    B,v,eg=reg(Y[a],O.Y[a]);V=C@B;w=d@B+v
    residual=np.linalg.norm(Y[a]@B+v-O.Y[a],axis=1)
    g=stats(O,V,w,root)
    current=cKDTree(frame).query(frame[root],13)[1][:,1:]
    ct=np.array([len(intersection(a,b)) for a,b in zip(prior,current)])
    # Classification on the whole system including atoms outside main aggregate.
    idx=np.flatnonzero(np.isin(O.sel,root));A=np.flatnonzero(np.isin(O.sel,strong))
    rec.append(dict(case=tag,bath=key,t=round(moment*.24,4),break_rms=eb,rms=eg,resid_med=np.median(residual),resid_max=max(residual),rms_no_max=np.sqrt(np.mean(np.sort(residual)[:-1]**2)),
       n=len(root),origin_HCP=sum(O.hcp[idx]),origin_FCC=sum(O.fcc[idx]),G2only_HCP=sum(O.hcp[A]),G2only_FCC=sum(O.fcc[A]),unchanged_shells=sum(ct==12),unchanged_edges=sum(ct),**g))
 wfile('persistence.csv',rec)
 np.savez_compressed('supplement.npz',**saves)
 for s in ('p','m'):
  for b in range(4):
   a=[r for r in rec if r['case'].endswith(s)and r['bath']==b]
   print(s,b,'minHCP',min(r['origin_HCP']for r in a),'minedges',min(r['unchanged_edges']for r in a),'final',a[-1]['origin_HCP'],a[-1]['origin_FCC'],'res',round(a[-1]['resid_max'],3), round(a[-1]['rms_no_max'],3),'linked',[r['cluster']for r in a])
if __name__=='__main__':main()

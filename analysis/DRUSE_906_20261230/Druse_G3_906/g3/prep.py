from measure import *
from seam import section
from pathlib import Path
D=Path('../du/data')
def prep(kind='raw',side=1):
 s=f'd0m_vac_{side}_raw'
 p=np.load(D/'states/p0m_vac.npz')
 ids=np.load(D/'states/p0m_vac-ids.npz');z=ids['pid'][ids['i'+str(side)]]
 Y=np.load(D/('states' if kind in ['raw','rot'] else kind)/(s.replace('_raw','_rot'if kind=='rot'else '_raw')+'.npz'))
 x0=p['x'][0,:222];x=p['x'][-1];A=fit(x0,x[:222]);c=x[:222].mean(0)-x0.mean(0)@A
 y=Y['x'][-1];m=int(Y['old']);q=x[z];B=fit(q,y[:m]);d=y[:m].mean(0)-q.mean(0)@B
 sel=comps(y)[0];born=np.full(len(y),2);born[:m]=z>=222;origin=np.full(len(y),-1);origin[:m]=z
 M=A@B;C=c@B+d
 assert len(z)==m and all(np.isin(np.arange(m),sel))
 r=section(y,m,sel,M,C,np.eye(3))[0]
 hits=list(map(int,r['new_ids'].split()))
 X=y[sel];V=Y['v'][-1,sel]
 before=np.isin(sel,hits)
 return dict(x=X,v=V,sel=sel,origin=origin[sel],born=born[sel],hits=before,M=M,C=C)
if __name__=='__main__':
 for k,s in [('raw',1),('raw',0),('rot',1),('newbath',1),('half',1)]:
  p=prep(k,s)
  np.savez('data/'+(k if s else 'sister')+'.npz',**p)
  X=dz(p['x']);print(k,s,len(X),sum(p['hits']),np.round(X[p['born']==0].mean(0),1),'norm_max',round(np.linalg.norm(X,axis=1).max(),2))
  if s and k=='raw':
   print(np.round(X[p['hits']],1));print('seed_minmax',X[p['born']==0].min(0),X[p['born']==0].max(0));print('normal',np.ones(3)@p['M']/np.sqrt(3))

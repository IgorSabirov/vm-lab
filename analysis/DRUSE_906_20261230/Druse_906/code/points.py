from measure import *
import base64
def packed(x,fam):
 x=dz(x)
 u=analyze(x)
 rank=u['grain_id'].copy()
 near=np.where(rank>0)[0]
 if len(near):
  dd,jj=cKDTree(x[near]).query(x)
  use=dd<=1.38;rank[use]=rank[near[jj[use]]]
 p=np.zeros((len(x),10),dtype=np.uint8)
 p[:,:6]=np.ascontiguousarray(np.rint(x*500),dtype='<i2').view('u1').reshape(-1,6)
 p[:,6]=fam;p[:,7]=u['class_id'];p[:,8]=rank;p[:,9]=u['surface']
 return [base64.b64encode(p.tobytes()).decode('ascii'),round(float(np.linalg.norm(x,axis=1).max()),3),len(x),int(np.sum(fam==2)),u['summary']['fcc'],u['summary']['hcp'],u['summary']['n_distinct_exposed']]
def loadpoints():
 out={}
 for k,s,f in product(range(4),'mp',['vac','twin']):
  tag=f'p{k}{s}_{f}'
  a,_,x,_,n=loaded(tag)
  t=np.load(path/(tag+'-ids.npz'));pid=t['pid']
  _,_,z,_,m=loaded(tag+'-break')
  sets=[packed(a[:n],0),packed(x[pid],(pid>=n).astype(int)),packed(z,(pid>=n).astype(int))]
  for r in (0,1):
   _,_,y,_,m=loaded(f'd{k}{s}_{f}_{r}_raw')
   sel=comps(y)[0];ancestry=np.full(len(y),2)
   ancestry[:m]=pid[t['i'+str(r)]]>=n
   sets.append(packed(y[sel],ancestry[sel]))
  out[tag]=sets
 Path('views.json').write_text(json.dumps(out,separators=(',',':')))
if __name__=='__main__':loadpoints()

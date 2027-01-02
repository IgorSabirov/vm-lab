"""Reproduce the long extension and endpoint contrasts. No model input here."""
from pathlib import Path
import numpy as np,sys,json,csv,math,hashlib
from scipy.stats import t as student
src=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
B=256;T=8192;n=16384
if src.is_dir():
 x=np.stack([np.fromfile(src/f'{b}.bin',dtype='<i4').reshape(4,4,T) for b in range(B)])
 assert np.abs(x).max()<32768
 x=x.astype('<i2')
 np.savez_compressed(out/'increments.npz',increments=x)
else:x=np.load(src,allow_pickle=False)['increments']
assert x.shape==(B,4,4,T)
assert x.dtype==np.dtype('<i2')
assert hashlib.sha256(x.tobytes()).hexdigest()=='1e85f0b153c915ba371a3f81a01725b6c70a8e87ddc593f141d9886656dd1f55'
# LongG906 C: little-endian int32, C order [batch, time, ray].
old=x[:,:,:,:1024].sum(axis=1,dtype='<i4').transpose(0,2,1)
assert hashlib.sha256(old.tobytes()).hexdigest()=='61e6c6dfaf672fba3a66ea52cf22409f28edf6f732208a1d9b272109927575b2'
q=float(student.isf(.005/100000,B-1))
def tab(name,names,rows):
 with open(out/name,'w',newline='') as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(names)
  for row in rows:w.writerow([format(i,'.13g') if isinstance(i,(float,np.floating)) else i for i in row])
def st(y):
 m=y.mean(axis=0);e=y.std(axis=0,ddof=1)/math.sqrt(B)
 return m,e,m-q*e,m+q*e
def names(cols):return [k+'_'+a for k in cols for a in ('mean','se','lo','hi')]
v=x.sum(axis=1,dtype='i4')/(4*n)
lev=1+np.cumsum(v,axis=-1)
assert lev.min()>0
sp,sm,gp,gm=lev.transpose(1,0,2)
series={'BG':gm-gp,'BS':sm-sp,'BK':(gm-gp)-(sm-sp)}
ts=[np.arange(1,T+1),*lev.mean(0)]
for y in series.values():ts.extend(st(y))
tab('steps.csv',['t','Splus','Sminus','Gplus','Gminus']+names(series),zip(*ts))
def val(y,t):return y[:,t-1] if t else np.zeros(B)
def avg(y,l,r):return (val(y,r)-val(y,l))/(r-l)
def row(l,r):
 return [l+1,r,*[z for y in series.values() for z in st(val(y,r))],*[z for y in series.values() for z in st(avg(y,l,r))],*[avg(y,l,r).mean() for y in (sp,sm,gp,gm)]]
header=['start','end']+names([*series,'dG','dS','dK'])+['dSplus','dSminus','dGplus','dGminus']
tab('windows256.csv',header,[row(l,l+256) for l in range(0,T,256)])
pairs=[(0,256),(256,512),(512,1024),(256,1024),(1024,2048),(2048,4096),(4096,8192),(1024,8192),(6144,8192),(7168,8192),(0,8192)]
tab('periods.csv',header,[row(l,r) for l,r in pairs])
contrasts=[]
for key,y in series.items():
 pre=avg(y,256,1024)
 post=avg(y,1024,8192)
 for tag,u in [('speed_post_minus_pre',post-pre),('B8192_linear_from_256_1024',val(y,1024)+7168*pre),('B8192_minus_linear',7168*(post-pre)),('B8192_minus_B1024',7168*post),('B8192_minus_B4096',4096*avg(y,4096,8192)),('speed_last4096_minus_1025_2048',avg(y,4096,8192)-avg(y,1024,2048))]:
  contrasts.append([key,tag,*st(u)])
tab('contrasts.csv',['key','contrast','mean','se','lo','hi'],contrasts)
# Models interpolate t=1024,4096. Covariance retained by deleting one whole group.
y=series['BG'][:,[1023,4095,8191]]
def fit(y,k):
 a,b,c=y.T
 if k=='power0':
  pred=a*(b/a)**1.5; floor=np.zeros_like(pred)
 elif k=='log':
  pred=a+1.5*(b-a);floor=np.full_like(pred,np.nan)
 else:
  r={'linear':1.,'inverse':-1.,'sqrt_inverse':-.5}[k]
  pred=a+(b-a)*((8**r-1)/(4**r-1))
  floor=a-(b-a)/(4**r-1) if r<0 else np.full_like(pred,np.nan)
 return np.stack([pred,floor,c-pred],axis=-1)
rows=[]
for k in ('linear','log','power0','sqrt_inverse','inverse'):
 p=fit(y.mean(axis=0),k); leave=fit((y.sum(axis=0)-y)/(B-1),k)
 e=leave.std(axis=0)*math.sqrt(B-1)
 rows.append([k,*p,e[-1],p[-1]-q*e[-1],p[-1]+q*e[-1]])
tab('models.csv',['model','forecast8192','assumed_limit','observed_minus_forecast','difference_se','lo','hi'],rows)
def summary(y):
 m,e,l,h=st(y)
 return dict(min_lower_from2=float(l[1:].min()),n_neg=int((h<0).sum()),n_pos=int((l>0).sum()),max_z=float(np.max(np.abs(m/e))))
meta=dict(groups=B,starts=4*B,ticks=T,n=n,q=q,increment_sha256=hashlib.sha256(x.tobytes()).hexdigest(),prefix_elements=int(old.size),prefix_match=True,controls={k:summary(y) for k,y in series.items()})
u=(x[:,:,3,:].astype('i4')-x[:,:,2,:]).cumsum(axis=-1).reshape(-1,T)
meta['individual']=dict(positive8192=int((u[:,-1]>0).sum()),zero8192=int((u[:,-1]==0).sum()),negative8192=int((u[:,-1]<0).sum()),nonpositive_after1024=int((u[:,1024:].min(axis=1)<=0).sum()),min8192=float(u[:,-1].min()/n),max8192=float(u[:,-1].max()/n))
meta['relative_gap_G']={t:float((gm[:,t-1].mean()-gp[:,t-1].mean())/((gm[:,t-1].mean()+gp[:,t-1].mean())/2)) for t in (256,1024,2048,4096,8192)}
(out/'meta.json').write_text(json.dumps(meta,indent=2)+'\n')
print(json.dumps(meta['controls']))

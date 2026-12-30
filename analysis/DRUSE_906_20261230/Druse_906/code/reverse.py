"""Float trajectory inversion for an independent experiment, all atoms included. Compare against held-out forward frames."""
from measure import *
def standard(tag):
 d=np.load(path/(tag+'.npz'));x=d['x'];v=d['v'];f=d['thermo'][:,1];ts=d['j'];dt=float(d['dt'])
 m=MD(x[-1],-v[-1],dt)
 out=[]
 for j in range(len(ts)-1,0,-1):
  for fac in f[ts[j-1]:ts[j]][::-1]:
   if fac!=1:
    u=m.get('v');a=u.mean(0);m.set('v',a+(u-a)/fac)
   m.run(round(.24/dt))
  q=m.get('x');w=m.get('v')
  dx=np.sqrt(np.mean(((q-x[j-1])**2).sum(1)))
  dv=np.sqrt(np.mean(((w+v[j-1])**2).sum(1)))
  out.append(dict(tag=tag,back=round((ts[-1]-ts[j-1])*.24,4),rms_x=dx,rms_v=dv))
  if dx>1.:break
 m.close();return out
if __name__=='__main__':
 rows=[]
 for t in ['p0m_vac-break','p0m_vac','d0m_vac_0_raw','d0m_vac_1_raw']:
  rows+=standard(t);print(rows[-1],flush=True)
 write('float_inverse.csv',rows)

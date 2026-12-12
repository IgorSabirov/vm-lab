from pathlib import Path
import sys,numpy as np,pandas as pd
d=Path(sys.argv[1])
def load(s):return pd.read_csv(d/(s+'.csv'),float_precision='round_trip')
c=load('contrasts')
m=load('measurements')
assert np.isfinite(m.select_dtypes('number')).all().all()
assert m.residual_J.abs().max()<1.e-14
print("peak abs mechanical balance error J",m.residual_J.abs().max())
assert (load('independent').error_ns.abs()<1).all()
assert (load('cone').max_error<1.e-10).all()
assert load('baseline').query("N>=4096").difference_ns.abs().max()<.1
for n in sorted(m.N.unique()):
 q=m[(m.N==n)&(m.test=='on')]
 assert q.v6.nunique()==1 and q.bit.tolist()==[0.,1.,0.,1.]
 x=c[c.N==n]
 scan=x[x.test=='scan']
 assert (np.diff(scan.swap_ns)>0).all()
 y=x[~x.test.isin(['scan','relax'])].set_index('test')
 assert y.loc['on'].native_ns<0<y.loc['on'].swap_ns
 assert y.loc['on'].memory_ns<0 and y.loc['on'].field_ns<0
 assert abs(y.loc['root'].swap_ns)<.001
 assert y.loc['inverse'].native_ns==y.loc['on'].swap_ns
 assert y.loc['off'].memory_ns==y.loc['weak'].memory_ns==y.loc['same_launch'].memory_ns==0
 assert y.loc['late_remove'].native_ns==y.loc['on'].native_ns
 assert abs(y.loc['without_field'].field_ns)<.01
 assert abs(y.loc['on'].swap_ns-y.loc['refined'].swap_ns)<.1
 assert abs(y.loc['on'].swap_ns-y.loc['no_clamp'].swap_ns)<.1
 print(n,(y.loc['on'].memory_ns,y.loc['on'].field_ns,y.loc['on'].swap_ns),y.loc['root'].a_mrad*1000)
c=c[c.test=='on'].set_index('N')
assert abs(c.loc[8192].swap_ns)>5*(abs(c.loc[8192].memory_ns-c.loc[4096].memory_ns)+abs(c.loc[8192].field_ns-c.loc[4096].field_ns))
print('checked',len(m),'continuations including scan, controls and repeated base cases')

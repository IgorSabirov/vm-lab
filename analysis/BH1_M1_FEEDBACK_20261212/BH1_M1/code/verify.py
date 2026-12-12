from pathlib import Path
import numpy as np, pandas as pd, sys
o=Path(sys.argv[1])
def read(s): return pd.read_csv(o/s)
r=read("results/responses.csv")
assert (r.first3==0).all() and (r.err_J<2e-15).all()
assert (r.loc[(r.setting=='C0')|(r['mode']=='off'),'max_dt_us']==0).all()
g=r[(r['mode']=='shot') & (r.N==8192)].set_index("setting")
assert g.packet_J.nunique()==1 and 1.131e-5<g.packet_J.iloc[0]<1.134e-5
u=g.loc['C0.45']
assert max(u.echoPsi,u.echoU)<.001 and u["argmax"]==6
assert .43<u.max_dt_us<.45 and 320<g.loc['B'].max_dt_us<327
h=read("runs/holdout/holdout.csv")
dt=np.diff(h[h.N==4096].sort_values("lambda").t6.to_numpy())[0]*1e6
assert abs(dt-u.max_dt_us)<.003
print("Independent t6 difference in us",dt)
c=read("runs/pretick/controls.csv")
for n,d in c.groupby('N'):
 assert len(d)==28 and (d.E3==(d.lam>0)).all() and (d.T3==(d.lam>0)).all()
 print(n, "28/28 by T3 and E3, minimum absolute margins",abs(d.t).min(),abs(d.e).min())
s=read("results/sensitivity.csv")
assert (s.ratio_norm>.01).all()
res=read("results/residues.csv")
assert len(res)==36 and res[res.N==1024].ratio.max()<1e-13
assert np.allclose(res.winding,1) and (res.relerr<1e-7).all()
print('Checks passed')
# Bound for independently bounded elapsed time errors in t1, t3, t6.
import json
q=o/'runs/pretick'
cal=json.loads((q/'coefficients.json').read_text())
k=cal['coeff'][0]
b=5.99231299-k*cal['reference'][0]
margins=[]
for f in sorted(q.glob("N*.csv")):
    n,lam,delta=f.stem.split("_")
    v=np.loadtxt(f,delimiter=',',skiprows=1)[:,1]
    m=v[5]-k*v[2]-b*v[0]
    assert (m>0)==(float(lam)>0)
    margins.append(abs(m))
assert len(margins)==56
limit=min(margins)/(1+abs(k)+abs(b))
print('Minimum absolute time margin in s',min(margins),'sufficient error bound in s',limit)
assert limit>1.1e-8

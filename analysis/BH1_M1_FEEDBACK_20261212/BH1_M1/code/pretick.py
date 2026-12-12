import json,sys,subprocess,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np,pandas as pd
p=Path(sys.argv[1]).resolve()
o=Path(sys.argv[2]).resolve();o.mkdir(exist_ok=False)
def ref(d):
 a=np.loadtxt(p/f'N2048_0_{d}.csv',delimiter=',',skiprows=1)
 return np.r_[a[2,1]/a[0,1],a[5,1]/a[0,1],(a[2,2]/a[0,2])**2,(a[5,2]/a[0,2])**2]
x=ref(0);d=ref(1e-5)-ref(-1e-5)
coef=[d[1]/d[0],d[3]/d[2],d[1]/d[3]]
(o/'coefficients.json').write_text(json.dumps(dict(reference=x.tolist(),coeff=coef)))
prog=(p/'test.cpp').read_text().replace('double v1=0,t1=0;','double v1=0,t1=0,E3=0,T3=0;').replace('if(tick==6){',f'''
    if(tick==3){{E3=v*v/v1/v1;T3=time/t1;}}
    if(tick==6){{
      double e=v*v/v1/v1, t=time/t1;
      double te=(t-5.99231299)-{coef[0]:.17g}*(T3-{x[0]:.17g});
      double ee=(e-0.94250965)-{coef[1]:.17g}*(E3-{x[2]:.17g});
      double both=(t-5.99231299)-{coef[2]:.17g}*(e-{x[3]:.17g});
      std::cout<<std::setprecision(17)<<(e<.94250965)<<" "<<(t>5.99231299)<<" "<<(ee<0)<<" "<<(te>0)<<" "<<(both>0)<<" "<<ee<<" "<<te<<" "<<both;
    ''')
(o/'meter.cpp').write_text(prog)
subprocess.run(['g++','-std=c++17','-O3','meter.cpp','-o','meter'],check=True,cwd=o)
def job(args):
 n,m,d=args
 r=subprocess.check_output(['./meter',f'N{n}_{m}_{d}',str(n),str(m),'.6','0',str(d)],cwd=o)
 return [n,m,d]+list(map(float,r.split()))
st=time.monotonic()
tasks=[(n,m,sign*d) for n in [1024,2048] for m in [0,.45] for d in [3e-6,3e-5,7e-5,.00015,.0003,.0006,.0009] for sign in [-1,1]]
with ThreadPoolExecutor(4) as pool:
 df=pd.DataFrame(pool.map(job,tasks),columns='N lam d E T E3 T3 mix e t both'.split())
df.to_csv(o/'controls.csv',index=False)
(o/'meter').unlink()
(o/'runtime.json').write_text(json.dumps(dict(seconds=time.monotonic()-st)))
for n,g in df.groupby('N'):
 print(n)
 for k in ['E','T','E3','T3','mix']:
    fail=g[g[k]!=(g.lam>0)]
    print(k,len(g)-len(fail),len(g),sorted(set(fail.d.abs())))
 print(g.groupby('lam')[['e','t','both']].agg(['min','max']))

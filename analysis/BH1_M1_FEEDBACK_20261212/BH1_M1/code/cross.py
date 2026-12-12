from pathlib import Path
import subprocess,json,time,concurrent.futures as cf,sys
import numpy as np, pandas as pd
o=Path(sys.argv[1]).resolve();o.mkdir(exist_ok=False)
src=Path(__file__).resolve().parent
subprocess.run(['g++','-O3','-std=c++17',str(src/'check.cpp'),'-o',str(o/'check')],check=True)
tasks=[(n,m,s,x) for n in [1024,2048,4096] for m in ['shot','rec'] for s,x in [('A',0),('B',-1),('C0.3',.3),('C0.6',.6)]]
def run(t):
 n,md,tag,x=t
 cmd=['./check',f'{md}_{n}_{tag}',str(n),str(x),'.6',str(int(md=='rec'))]
 a=subprocess.run(cmd,cwd=o,capture_output=True)
 a.check_returncode()
st=time.monotonic()
with cf.ThreadPoolExecutor(4) as pool:list(pool.map(run,tasks))
(o/'check').unlink()
(o/'log.json').write_text(json.dumps(dict(seconds=time.monotonic()-st,tasks=tasks),indent=2))
rs=[]
for n,m,s,_ in tasks:
 def get(q):return pd.read_csv(o/f'{m}_{n}_{q}.csv',float_precision='round_trip')
 dt=(get(s).t-get('A').t)*1e6
 rs.append((m,s,n,dt[3],dt[4],dt[5],dt[6],dt[14],dt.abs().max(),dt.diff().abs().max()))
r=pd.DataFrame(rs,columns='mode setting N t4 t5 t6 t7 t15 max_dt_us max_dperiod_us'.split());print(r.to_string(index=False))
r.to_csv(o/'table.csv',index=False)

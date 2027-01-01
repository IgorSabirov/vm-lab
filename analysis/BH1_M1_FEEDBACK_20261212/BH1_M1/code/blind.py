from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import sys,time,subprocess,json
o=Path(sys.argv[1]).resolve();o.mkdir(exist_ok=False)
src=Path(__file__).resolve().parent
# Insert a single real-time latch in the independent integrator. No model label is supplied to the latch.
c=(src/'check.cpp').read_text()
c=c.replace('X x{0,7.9119288929};','double v1=0,t1=0; X x{0,7.9119288929*(1+atof(argv[6]))};')
c=c.replace('tick,t,v','tick,t,v,energy_bit,time_bit')
i=c.index('ts<<++tick');j=c.index(';',i)+1
c=c[:i]+r"""
    ++tick;
    double time=h*(n-1+l);
    double v=move(x,phase,h*l,prev,prev+l*(wave-prev)).v;
    if(tick==1){v1=v;t1=time;}
    if(tick==6){
      ts<<tick<<','<<time<<','<<v<<','<<(v*v<.94250965*v1*v1)<<','<<(time>5.99231299*t1)<<'\n';
      return 0;
    }
    ts<<tick<<','<<time<<','<<v<<",-1,-1\n";
"""+c[j:]
c=c.replace('T=9','T=3.6').replace('ceil(4.85/h)','ceil(2.15/h)')
(o/'test.cpp').write_text(c)
subprocess.run(['g++','-O3','-std=c++17','test.cpp','-o','blind'],cwd=o,check=True)
def go(t):
 n,m,d=t
 name=f'N{n}_{m}_{d}'
 subprocess.run(['./blind',name,str(n),str(m),'.6','0',str(d)],cwd=o,check=True)
 a=pd.read_csv(o/(name+'.csv'),float_precision='round_trip')
 assert len(a)==6
 return [n,m,d,a.t[5],a.t[5]/a.t[0],(a.v[5]/a.v[0])**2,int(a.energy_bit[5]),int(a.time_bit[5])]
st=time.monotonic()
with ThreadPoolExecutor(4) as pool:
 rows=list(pool.map(go,[(n,m,d) for n in [1024,2048,4096] for m in [0,.45] for d in ([0] if n>2048 else [0,1e-6,-1e-6,1e-5,-1e-5,1e-4,-1e-4,1e-3,-1e-3])]))
a=pd.DataFrame(rows,columns='N lambda initial_error t6 t6_t1 K6_K1 Ebit Tbit'.split())
a.to_csv(o/'holdout.csv',index=False)
(o/'blind').unlink()
(o/'runtime.json').write_text(json.dumps({'seconds':time.monotonic()-st}))
print(a[a.N>=2048].to_string(index=False,float_format=lambda x:f'{x:.10f}'))

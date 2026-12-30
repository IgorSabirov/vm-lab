"""Secondary resolution controls for the late response. Run like windows.py."""
import windows as w
from scan import calculate
import numpy as np
def evaluate(arg):
 m,n,gl,style=arg
 T=w.C.temperatures(n)
 z={}
 for t in np.array_split(T,(n*gl+85000-1)//85000):
    s=calculate(t,m,gl,style,alt=False)
    for k in ['electron','spec']:z.setdefault(k,[]).append(s[k])
 w.d[m]={k:np.concatenate(v) for k,v in z.items()}
 rows=w.run((m,3200,'A','L','shape'))[1]
 return [dict(name=m,n=n,order=gl,method=style,cut=r['at'],**{k:v for k,v in r.items()if k.startswith('tail_')})for r in rows]
if __name__=='__main__':
 with w.ProcessPoolExecutor(2)as pool:
    w.write('refine_late',[x for rows in pool.map(evaluate,[(m,n,g,style)for m in ('H','QD')for n,g,style in [(1601,160,'cubic'),(801,320,'cubic'),(801,160,'linear')]])for x in rows])

"""Small interval where clamping yaw alone changes the direction of the phase wave."""
from concurrent.futures import ThreadPoolExecutor
import csv
from floquet import out, np, prepare, shoot, scale
from near_boundary import endpoint

if __name__=='__main__':
    r=.07;delay=.332673
    s,P,*_=prepare(r,.001)
    u,_=shoot(np.r_[s/scale,P],r,19200)
    tasks=[(r,u[:-1]*scale,u[-1],dt,delay,k,10)
           for dt in (.000125,.0000625,.00003125) for k in ('free','translation_only')]
    with ThreadPoolExecutor(4) as pool, (out/'rotation_example.csv').open('w') as f:
        rows=list(pool.map(endpoint,tasks))
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)

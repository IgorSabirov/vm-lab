"""Bisect local plus/minus boundaries at fixed converged preparation and refined time steps."""
import csv
from concurrent.futures import ThreadPoolExecutor
from floquet import out, np, prepare, shoot, scale
from near_boundary import endpoint

def bisect(case):
    r,y,P,dt,kind=case
    lower,upper=(.3310,.3320) if kind=='rotation_only' else (.3320,.3330)
    def label(d):
        return endpoint((r,y,P,dt,d,kind,10))['final_mode']
    assert label(lower)=='plus' and label(upper)=='minus'
    for _ in range(9):
        middle=(lower+upper)/2
        value=label(middle)
        if value=='plus': lower=middle
        elif value=='minus': upper=middle
        else: raise RuntimeError((r,dt,kind,middle,value))
    return dict(radius_mm=round(1000*r),dt=dt,control=kind,plus_delay=lower,minus_delay=upper,
                midpoint=(lower+upper)/2,period_s=P)
if __name__=='__main__':
    jobs=[]
    for r in (.07,.085):
        state,P,*_=prepare(r,.001)
        u,row=shoot(np.r_[state/scale,P],r,19200)
        for dt in (.000125,.0000625):
            for kind in ('free','translation_only','rotation_only'):
                jobs.append((r,u[:-1]*scale,u[-1],dt,kind))
    with ThreadPoolExecutor(4) as pool, (out/'precision_bounds.csv').open('w') as f:
        writer=None
        for row in pool.map(bisect,jobs):
            if writer is None: writer=csv.DictWriter(f,fieldnames=row);writer.writeheader()
            writer.writerow(row);f.flush()

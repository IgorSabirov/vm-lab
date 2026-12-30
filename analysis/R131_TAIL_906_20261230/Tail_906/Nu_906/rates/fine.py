"""Paired cutoff convergence at the four requested thresholds, L."""
from base import *
def one(job):
    m,q,s,T=job
    v=call(m,q,hi=T,scheme=s)
    y=call(m,q,hi=T,r=0.,scheme=s)
    assert min(y[:3])>0 and y[4]<1e-8
    return dict(mask=c.name(m),table='L',q=q,scheme=s,T=T,**vec(delta(y,v)),mass=y[4])
if __name__=='__main__':
    jobs=[(m,q,s,T)for m in [0,4] for q,s in [(3200,'A'),(3200,'R'),(6400,'A'),(6400,'R'),(12800,'A')] for T in [70,80,100,120]]
    with ProcessPoolExecutor(int(os.getenv('JOBS','2')))as pool:write('fine',pool.map(one,jobs))

"""Diagnostic removal of the reverse npdg coefficient below selected temperatures."""
from probe import *
def single(job):
    table,q,m,period=job
    u=solve(m,period,q,table,log=False)[1]
    rows=[]
    for T in [64,61,60,55,50,46]:
        ref=np.full((2,72),float(T))
        v,w=[solve(m,period,q,table,mode=mode,ref=ref,log=False)[1] for mode in (4,5)]
        rows.append(dict(table=table,q=q,mask=m,period=period,threshold_keV=T,**dict(zip(('D','Y','Li'),1e6*np.log(v[:3]/w[:3]))),mesh_ppm=max(abs(1e6*np.log(w[:3]/u[:3])))))
    return rows
if __name__=='__main__':
    with ProcessPoolExecutor(int(os.getenv('CUTOFF_JOBS','2')))as pool:
        write('cutoff',[r for rows in pool.map(single,product('LR',[800,1600,3200],[0,15],[1.])) for r in rows])

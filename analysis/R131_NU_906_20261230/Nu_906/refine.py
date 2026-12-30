"""Change thermal knots, weak quadrature, and interpolation independently."""
from scan import *
masks=['zero','QD','H','H_equal','MH','VQMH_neff']
settings={'coarse':(401,160,'cubic'),'dense':(1601,160,'cubic'),'gl80':(801,80,'cubic'),'gl320':(801,320,'cubic'),'linear':(801,160,'linear')}
def compute(task):
    name,tag=task
    n,g,style=settings[tag]
    T=temperatures(n)
    # Chunk the integral for finer settings only in photon temperature.
    chunks=np.array_split(T,(n*g+100000-1)//100000)
    data=[calculate(t,name,g,style,alt=False) for t in chunks]
    vals={k:np.concatenate([r[k]for r in data])for k in data[0]}
    d={"zero":{},name:vals}
    runs=['avg','electron','spec']if tag!='linear' else ['spec']
    if name=='zero':runs+=['id','clock','selfid']
    out=[row(name,3200,s,tag,T,d)for s in runs]
    print(name,tag,flush=True)
    return out
if __name__=='__main__':
    with ProcessPoolExecutor(int(os.getenv('REFINE_JOBS','3')))as p:wr('refine',(x for r in p.map(compute,[(m,tag)for tag in settings for m in masks])for x in r))

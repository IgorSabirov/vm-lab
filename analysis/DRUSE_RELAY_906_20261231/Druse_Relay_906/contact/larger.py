from experiment import *
import experiment
def build_large():
 for tag in ROOTS:
    v=extract(read(tag),3.4)
    np.savez('inputs/L'+tag+'.npz',**v)
def big_init(tag,b,j,seed=3112907):
    w=np.load('inputs/L'+tag+'.npz')
    rng=np.random.default_rng([seed,ROOTS.index(tag),b])
    g,u=gas(rng,rin=4.90)
    xs=w['x'];m=len(xs[0])
    y=np.vstack([xs[j],g])
    es=np.array([energy(np.vstack([x,g])) for x in xs])
    v=temp(xs[j],rng.normal(size=(m,3)),.055+2*(es.mean()-es[j])/(3*m-3))
    return y,np.vstack([v,u]),m,w['n']
def run_large(arg):
    experiment.init=big_init
    return process(arg)
if __name__=='__main__':
    series=sys.argv[1]
    if series=='prep':build_large()
    else:
        dt=dict(large=.004,largeH=.002,largeQ=.001)[series]
        tasks=[(tag,b,j,dt,series) for b,tag,j in product(range(4 if series=='large' else 1),ROOTS,range(4))]
        with ProcessPoolExecutor(int(sys.argv[2])) as pool:
            for i,(r,t) in enumerate(pool.map(run_large,tasks,chunksize=1)):print(i+1,r[0]['root'],r[0]['b'],r[0]['j'],t,flush=True)
        gather(series)

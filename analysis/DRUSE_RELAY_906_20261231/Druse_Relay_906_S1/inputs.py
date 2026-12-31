"""Run from parent contact as documented."""
from larger import *
def digest(x):return hashlib.sha256(x.tobytes()).hexdigest()
def validate(key):
    t,b,j=key
    x,v,m,n=big_init(t,b,j)
    name=f'{t}_{b}_{j}'
    p=Path('state/large')/(name+'.npz')
    with np.load(p) as w:
        assert np.array_equal(x,w['x'][0])
        h=w['th'][0]
    _,_,first=run(x,v,dt=.004,blocks=1,save=1)
    assert np.array_equal(h,first[0])
    _,_,second=run(x,v,dt=.002,blocks=1,save=1)
    return dict(root=t,b=b,j=j,seed=m,x=digest(x),v=digest(v),gas_x=digest(x[m:]),gas_v=digest(v[m:]),h4=digest(h),h2=digest(second[0]),E=h[4])
if __name__=='__main__':
    with ProcessPoolExecutor(2) as pool:
        rows=list(pool.map(validate,product(ROOTS,range(4),range(4))))
    for i in range(0,128,4):
        z=rows[i:i+4]
        assert len({(r['gas_x'],r['gas_v'])for r in z})==1
        assert np.ptp([r['E']for r in z])<1e-9
    savecsv('results/input_S1.csv',rows)
    print(len(rows))

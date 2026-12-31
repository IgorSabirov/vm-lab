from larger import *
from five import compute
from lab import calculate
def one(arg):
    tag,b,j,dt,series=arg
    name=f'{tag}_{b}_{j}'
    fn=Path('state')/series/(name+'.npz')
    if not fn.with_suffix('.csv').exists():run_large(arg)
    with np.load(fn) as w,np.load('state/large/'+fn.name) as u:
        x,v,m,n=big_init(tag,b,j)
        assert np.array_equal(x,u['x'][0]) and np.array_equal(x,w['x'][0])
        assert np.array_equal(w['x'][-1,m:],w['F'][0]) and w['F'].shape==(6,1450,3)
    return name,compute(fn),calculate(fn)
if __name__=='__main__':
    series='S1'
    tasks=[(t,b,j,.002,series) for b,t,j in product([1,2,3],ROOTS,range(4))]
    with ProcessPoolExecutor(int(sys.argv[1])) as pool:
        U=[];V=[]
        for i,(tag,r,v) in enumerate(pool.map(one,tasks)):
            U.append(r);V.append(v)
            print(i+1,tag,r['plane'],flush=True)
            if i%4==3:
                savecsv('results/five_S1.csv',U);savecsv('results/lab_S1.csv',V)
    gather(series)

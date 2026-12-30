"""Native M1 trit setup, direct and shifted coordinates. No reset. Both time rays."""
from compare import *
import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import permutations
# Reuse untouched launch and RHS of board/trits.py from M1_906.
def make(fine=False):
    source=Path(__file__).with_name('trits.py').read_text()
    f=source[source.index('def run_trits'):source.index('    def rising')]
    f=f.replace('R,kind,vel,level','R,kind,vel,level,ray')
    if fine:
        f=f.replace("[.001,.0005][level]",".00025").replace("1e-13/10**level","1e-15").replace("1e-10/10**level","1e-12")
    f+="""
    def rising(t,y):return y[3]
    rising.direction=ray
    sol=solve_ivp(rhs,(0,.65*ray),y0,events=rising,**opts)
    assert sol.success and len(sol.t_events[0])==2
    assert sol.t_events[0][0]==0 and sol.y_events[0][1][10]>0
    return sol.t_events[0][1]
"""
    dd=dict(globals(),s=np.ones(7))
    exec(f,dd)
    return dd['run_trits']
tick=make()
def colors(w):
    return ''.join(str(((int(d,16)>>i)&1)+2*((int(d,16)>>(i+2))&1)) for i in (0,1) for d in w)
def one(t):
    R,kind,ray,w,code=t
    vel=np.array([{'1':1,'2':-1,'3':0}[c] for c in code[:3]+'1'+code[3:]])*speed
    a,b=[tick(R,kind,vel,k,ray)for k in (0,1)]
    assert abs(a-b)<1e-10
    return R,kind,ray,w,code,a,b
def main():
    words=['6BD','E79','BD6','79E','D6B','9E7']
    assert [colors(w)for w in words[:2]]==['213132','231312']
    archive=list(csv.DictReader(open(Path(__file__).with_name('trits.csv'))))
    runs=[(R,k,s,w,colors(w))for R in (1,2)for k in ('flat','live')for s in (1,-1)for w in words]
    runs+=[(1,'locked',s,w,colors(w))for s in (1,-1)for w in words[:2]]
    runs+=[(int(r['R']),r['support'],1,'original',r['colors'])for r in archive if r['level']=='1']
    out=Path(sys.argv[1]);out.mkdir(exist_ok=True)
    with (out/'ticks.csv').open('w')as f, ProcessPoolExecutor(max_workers=3) as pool:
        w=csv.writer(f,lineterminator='\n');w.writerow('radius support ray seed colors direct_s shift_s'.split())
        for row in pool.map(one,runs):
            print(*row,flush=True)
            w.writerow(row);f.flush()
            R,k,s,x,c,a,b=row
            if x=='original':
                ref=next(float(r['autonomous_tick_s']) for r in archive if int(r['R'])==R and r['support']==k and r['colors']==c and r['level']=='1')
                assert abs(b-ref)<1e-10
if __name__=='__main__':main()

"""Switch the H sector for each colour comparison. Keep the same times and doses."""
from base import *
from scipy.optimize import brentq
def run(arg):
    w,s,q=arg;lib=libs['A'];hrows=[]
    for mask in (4,7):
        a=c.series(w,s,mask);b=c.series(w,s,mask+8)
        assert a[2]==b[2] and all(np.array_equal(a[i],b[i])for i in [0,1])
    def bg(m,F=1.,thermal=False,birth=c.begin):
        t,b,u=c.series(w,s,m);lib.design(-1 if thermal else 0,0,0,0,1,1)
        native=e.net;e.net=lib
        try:return e.solve(w,w=.02230,q=q,table='L',F=F,lam=1.,law=(t,b),birth=birth,details=True)[0]
        finally:e.net=native
    ua,ub=[c.series(w,s,m)[2]for m in (4,7)]
    for sector,start in [('H',c.begin),('off',0.),('earlier',55.26382753075068)]:
        a=bg(4,birth=start)
        f=brentq(lambda F:bg(7,F,True,start)[3]-a[3],.75,1.25,xtol=1e-14)
        for mode,F in [('raw',1.),('dose',float(ua/ub)),('neff',f)]:
            b=bg(7,F,birth=start)
            hrows.append(dict(word=w,sign=s,q=q,sector=sector,birth=start,mode=mode,units_ref=str(ua),units_raw=str(ub),F=F,units=F*float(ub),Neff_ref=a[3],Neff=b[3],**vec(delta(b,a)),**vec(a[:3],pre='src_'),**vec(b[:3],pre='dst_')))
    return hrows
if __name__=='__main__':
    with ProcessPoolExecutor(int(os.getenv('JOBS','2')))as pool:write('donor',(r for v in pool.map(run,product('AB',[1,-1],[1600,3200]))for r in v))

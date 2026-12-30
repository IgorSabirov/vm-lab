from base import *
from scipy.optimize import brentq
def run(arg):
    m,t,q=arg
    goal=call(q=q,Tonly=True)[3]
    def predict(f):return call(m,q,F=f,lam=t,Tonly=True)[3]
    n=128 if q==1600 else 16
    F=np.linspace(0,2,n+1)
    y=np.array([predict(v)for v in F])
    rows=[];name=c.name(m)
    for j,v in enumerate(F):
        rows.append(dict(mask=name,period=t,q=q,F=v,Neff=y[j],diff=y[j]-goal,secant='' if not j else (y[j]-y[j-1])/(v-F[j-1])))
    iv=np.flatnonzero((y[:-1]<goal)&(y[1:]>=goal))
    assert np.min(np.diff(y))>0
    root='';res=''
    if len(iv)==1:
        j=iv[0];root=brentq(lambda z:predict(z)-goal,F[j],F[j+1],xtol=1.e-13);res=predict(root)-goal
    return rows,dict(mask=name,period=t,q=q,n=n+1,target=goal,**dict(zip(['at0','at025','at05','at1','at2'],y[[0,n//8,n//4,n//2,n]])),min_slope=np.min(np.diff(y))*n/2,max_slope=np.max(np.diff(y))*n/2,intervals=len(iv),root=root,residual=res,margin=y[-1]-goal)
if __name__=='__main__':
    with ProcessPoolExecutor(int(os.getenv('JOBS','2')))as pool:
        rows=list(pool.map(run,product([0,4,8,12,15],[.5,1.,2.],[1600,3200])))
        write('after',[r for li,b in rows for r in li]);write('roots',[b for li,b in rows])

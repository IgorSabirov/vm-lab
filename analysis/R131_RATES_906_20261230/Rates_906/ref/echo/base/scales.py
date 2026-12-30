"""Check the conditional F=0 boundary under other mechanical period calibrations."""
import observe as o
from grid import *
from scipy.optimize import least_squares
def run(z):
    t,w,s,l=z
    metric=o.design(t)
    def evaluate(a,q):
        x=.02237+.00018*a[0]
        y=compute(w,s,15,w=x,F=a[1],lam=l,table=t,q=q)[0]
        return metric(x,y),y
    def fun(a):return evaluate(a,800)[0]
    def grad(a):
        return np.stack([(fun(a+d)-fun(a-d))/(2*h) if i==0 or a[i]>h else (fun(a+d)-fun(a))/h for i,(d,h) in enumerate(zip(np.diag([.003,.0005]),[.003,.0005]))],axis=1)
    r=least_squares(fun,[0.,.25],jac=grad,bounds=([-6,0],[6,2]),ftol=2.e-8,xtol=2.e-7,gtol=2.e-6,max_nfev=24)
    assert r.success
    p,y=evaluate(r.x,3200)
    test,y1=evaluate([0.,1.],1600)
    return [t,w,s,l,.02237+.00018*r.x[0],r.x[1],p@p,test@test,y1[6],y1[5]]
def main():
    v=e.read('out/rates.csv')
    o.J={t:np.diff(np.array([[float(a[k])for k in ['D','Y','Li']]for a in v if a['table']==t]).reshape(12,2,3),axis=1)[:,0].T/.5 for t in 'LR'}
    full()
    with ProcessPoolExecutor(workers) as pp:
        out=list(pp.map(run,product('LR','AB',signs,[.125,.25,.5,1.,2.,4.,8.])))
    e.write('scales','table word sign lambda omega F chi3200 chi_fixed_F1_w02237 Tmin_fixed_keV Tmax_fixed_keV',out)
    print('max F',max(a[5] for a in out))
if __name__=='__main__':main()

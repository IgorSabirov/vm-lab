"""Conditional Gaussian test, two nuclear tables, measured abundances and CMB."""
from grid import *
from scipy.linalg import block_diag
from scipy.optimize import least_squares
from functools import lru_cache
meta=json.load(open('obs/summary.json'))
def weighted(x,d):
    m=np.average(x,weights=d**-2)
    return m,max(1.,np.sqrt(np.sum(((x-m)/d)**2)/(len(x)-1)))/np.sqrt(np.sum(d**-2))
d,p,r=np.loadtxt('obs/D12.csv',delimiter=',',skiprows=1,usecols=(2,3,4)).T
y,b=np.loadtxt('obs/He.csv',delimiter=',',skiprows=1,usecols=(2,3)).T
mu,dy=weighted(y,b)
obj={'D':weighted(d/10,(p+r)/20),'Y':(4*mu/(1+4*mu),4*dy/(1+4*mu)**2)}
def deriv(job):
    tab,i,shift=job
    if tab=='L':
        r=e.v.copy();r[i]*=e.unc[i]**shift;ts=(e.interp(e.u,r),e.abc)
    else:
        r=np.array(e.qv);r[i]*=np.loadtxt(e.root/e.files[i][1])[:,2]**shift;ts=(e.interp(e.g,r),e.abc2)
    return [tab,e.ids[i],shift,*e.solve('0',w=.02237,q=1600,table=ts)[:3]]
def design(tab,rho=.98,sample='LBT'):
    a=obj if sample=='obj' else meta['LBT2026']
    sky=meta['Planck_BAO']
    m,sd=np.array([a['D'],a['Y'],meta['Li_star_PDG']]).T
    obs=np.r_[m,sky['mean']]
    R=np.eye(12);R[2,3]=R[3,2]=rho
    U=J[tab]@R@J[tab].T
    B=np.eye(6,3);B[5,1]=1
    V=block_diag(np.diag(sd**2),sky['cov'])+B@U@B.T
    idx=[0,1,3,4,5]
    L=np.linalg.inv(np.linalg.cholesky(V[np.ix_(idx,idx)]))
    # Profile stellar survival. All saved fits lie above the lower limit.
    def score(w,y):
        rr=np.r_[y[:3],w,y[3],y[1]]-obs
        z=L@rr[idx];li=rr[2]-(U@B[idx].T@L.T@z)[2]
        assert li>0
        return z
    return score
def evaluate(job):
    tab,w,s,m=job
    sc=design(tab)
    def theory(z,q):
        om=.02237+.00018*z[0];f=0. if m==-1 else z[1]
        y=e.solve('0',w=om,q=q,table=tab) if m==-1 else compute(w,s,m,w=om,q=q,F=f,table=tab)[0]
        return om,f,y
    def err(z):
        u,f,y=theory(z,800)
        return sc(u,y)
    z=[0.,.25] if m!=-1 else [0.]
    def grad(z):
        a=[]
        for i,h in enumerate([.003,.0005][:len(z)]):
            j=np.eye(len(z))[i]*h
            a.append((err(z+j)-err(z-j))/(2*h) if i==0 or z[i]>h else (err(z+j)-err(z))/h)
        return np.stack(a,axis=1)
    r=least_squares(err,z,jac=grad,bounds=([-6,0][:len(z)],[6,2][:len(z)]),ftol=2e-8,xtol=2e-7,gtol=2e-6,max_nfev=24)
    assert r.success
    u,f,y=theory(r.x,3200)
    v=sc(u,y)
    return [tab,w,s,m,name(m) if m>=0 else 'no_source',u,f,*y[:4],v@v,r.fun@r.fun,r.nfev]
def execute():
    global J
    with ProcessPoolExecutor(workers)as pool: rows=list(pool.map(deriv,product('LR',range(12),[-.25,.25])))
    e.write('rates','table id shift D Y Li',rows)
    J={t:np.diff(np.array([a[3:]for a in rows if a[0]==t]).reshape(12,2,3),axis=1)[:,0].T/.5 for t in 'LR'}
    cond=[];dist=[]
    for tt in 'LR':
        cases=[r for r in e.read('out/runs.csv') if r['case']=='main'and r['q']=='3200'and r['table']==tt]
        scores=[design(tt),design(tt,0.),design(tt,1.),design(tt,.98,'obj')]
        for w,s in product('AB',signs):
            Y={int(r['mask']):np.array([float(r[k])for k in ('D5','Yp','Li10','Neff')]) for r in cases if r['word']==w and int(r['sign'])==s}
            for m,y in Y.items():
                z=[sc(om,y)for sc in scores]
                cond.append([tt,w,s,m,name(m),*y,*[v@v for v in z],np.linalg.norm(z[0]-scores[0](om,Y[12]))])
            dist.append([tt,w,s,*[np.linalg.norm(scores[0](om,Y[15])-scores[0](om,Y[m])) for m in (0,4,12,13,14,7)]])
    e.write('observed','table word sign mask label D5 Yp Li10 Neff chi98 chi0 chi1 chi98_objects sigma_vs_MH',cond)
    e.write('distance','table word sign QD M MH VMH QMH VQM',dist)
    e.write('means','sample mean sigma',[[a,*obj[a]]for a in obj])
    jobs=[(tt,'-',0,-1)for tt in 'LR']+list(product('LR','AB',signs,[0,4,12,15]))
    with ProcessPoolExecutor(workers)as pool: fits=list(pool.map(evaluate,jobs))
    e.write('profiles','table word sign mask label omega F D5 Yp Li10 Neff chi3200 chi800 calls',fits)
    print(fits[0],fits[1],fits[5],flush=True)
if __name__=='__main__':execute()

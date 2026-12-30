"""Same-history, two discretizations. R denotes rate file only. No fit."""
from base import *
def one(task):
    s,t,q,n,m,f,k,h=task
    tb,r,w=vary(t,k,h)
    y=call(m,q,tb,f,r=r,hi=10000.,W=w,scheme=s)
    assert y[4]<1e-8
    return dict(solver='Radau5' if s=='R' else 'Alexander3',table=t,q=q,name=n,mask=m,F=f,key=k,shift=h,**vec(y[:3]),Neff=y[3],mass=y[4])
def plan():
    for q in [800,1600,3200]:
        for t,s in product('LR','AR'):
            for n,(m,f) in scenarios(q).items():
                yield s,t,q,n,m,f,'base',0.
                if q<3200:continue
                if n=='QD':
                    for k in ['ddHe3n','ddtp','photo','tau']:
                        for a in ([.25,.125] if k.startswith('dd') else [.001,.0005]):
                            for h in [a,-a]:yield s,t,q,n,m,f,k,h
                if s=='A' and t=='L':
                    yield s,t,q,n,m,f,'tau',math.log(880.4/879.4)
                    yield s,t,q,n,m,f,'tau',math.log(878.4/879.4)
def run():
    jobs=list(plan())
    with ProcessPoolExecutor(int(os.getenv('JOBS','2')))as pool:
        data=list(pool.map(one,jobs,chunksize=2))
    write('solver_runs',data)
    get=lambda r:np.array([r[k] for k in CH])
    idx={(r['solver'],r['table'],r['q'],r['name'],r['key'],r['shift']):get(r) for r in data}
    diff=[];ctr=[];der=[];tau=[]
    for t,q in product('LR',[800,1600,3200]):
        for n in scenarios(q):
            vals=[idx[s,t,q,n,'base',0.]for s in ['Alexander3','Radau5']]
            diff.append(dict(table=t,q=q,name=n,**vec(delta(vals[1],vals[0]))))
        for b,a in [('QD','M'),('QD','H'),('QD','H_equal'),('MH','VQMH'),('MH','VQMH_dose'),('MH','VQMH_neff'),('QD','MH_cross')]:
            def getc(s,key='base',z=0.):
                def ln(x):return np.log(idx[s,t,q,x,key,z])
                return 1e6*((ln('MH')-ln('M')-ln('H')+ln('QD'))if a=='MH_cross'else ln(a)-ln(b))
            x,y=getc('Alexander3'),getc('Radau5')
            ctr.append(dict(table=t,q=q,src=b,dst=a,**vec(x,pre='A_'),**vec(y,pre='R5_'),**vec(y-x,pre='diff_')))
            if q==3200 and t=='L':
                for sign in [-1,1]:
                    h=math.log((879.4+sign)/879.4)
                    u=getc('Alexander3','tau',h)
                    tau.append(dict(src=b,dst=a,delta_seconds=sign,**vec(x,pre='base_'),**vec(u,pre='changed_'),**vec(u-x,pre='diff_')))
        if q!=3200:continue
        for k in ['ddHe3n','ddtp','photo','tau']:
            for h in ([.25,.125] if k.startswith('dd') else [.001,.0005]):
                def dz(s):
                    return np.log(idx[s,t,q,'QD',k,h]/idx[s,t,q,'QD',k,-h])/(2*h)
                x,y=dz('Alexander3'),dz('Radau5')
                der.append(dict(table=t,key=k,h=h,**vec(x,pre='A_'),**vec(y,pre='R5_'),**vec((y-x)/x*100,pre='relpct_')))
    for key,rows in [('absolute',diff),('contrast',ctr),('deriv',der),('tau',tau)]:write('solver_'+key,rows)
    print('Complete',len(data),flush=True)
if __name__=='__main__':run()

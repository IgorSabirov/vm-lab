"""Run from ref/echo/base, python3 -B ../../../clock.py"""
import sys,os,csv,json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from itertools import product
sys.path.insert(0,'../..')
import probe as p
import engine as e
import coupling as c
OLD=Path('../../results');OUT=Path('../../../results')
weak0=np.loadtxt('data/control_control_weak.csv',delimiter=',',skiprows=1)[0,1]
tau=1./weak0
cols=['D','Y','Li']
def read(name):return e.read(OLD/(name+'.csv'))
def write(name,rows):
    with (OUT/('clock_'+name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def ppm(b,a):return 1e6*np.log(np.array(b)/np.array(a))
def run(key,tab,q,ref=None):
    w,s,m,l,F=key
    t,h,_=c.series(w,s,m)
    a,y,*_=p.solve(m,l,q,tab,F,mode=int(ref is not None),ref=ref,pulse=(t,h),log=ref is None)
    return a,y
def label(m,period=1.,F=1.,word='A',sign=1):return (word,sign,m,period,F)
def union(x,y):
    ia,ib=np.intersect1d(x[:,0],y[:,0],return_indices=True,assume_unique=True)[1:]
    assert len(ia)>.8*min(len(x),len(y))
    return x[ia][:,[0,1,3,5,6,68]],y[ib][:,[0,1,3,5,6,68]]
def peak(z,T,x,valid,pre):
    k=np.argmax(np.where(valid,abs(z),-1))
    return {pre+'_abs':abs(z[k]),pre+'_signed':z[k],pre+'_keV':T[k],pre+'_src_s':x[k,3 if x.shape[1]==72 else 2]}
def density(a,b):
    T=a[:,1]*1.e3
    ln_interp=np.interp(a[:,0],b[:,0],b[:,68])
    d=np.expm1(3*(ln_interp-a[:,68]))
    ret={}
    for name,valid in [('swap',a[:,6]>0),('swap_window',(T<=122)&(T>=46)),('swap_hot',(T>200)&(a[:,6]>0)),('swap_late',T<=80)]:
        ret.update(peak(d,T,a,valid,name))
    x,y=union(a[2::3],b[2::3]);T=x[:,1]*1.e3
    z=np.expm1(3*(y[:,5]-x[:,5]))
    for name,valid in [('all',T>0),('nuclear',x[:,4]>0),('window',(T<=122)&(T>=46)),('hot',(T>200)&(x[:,4]>0)),('above200',T>200),('late',T<=80)]:
        ret.update(peak(z,T,x,valid,name))
    ret['knots']=len(x)
    ret['dt_dx_max_window']=np.max(abs(y[(T<=122)&(T>=46),3]/x[(T<=122)&(T>=46),3]-1))
    ret['ln_rho_direct_error']=np.max(abs((y[x[:,4]>0,4]/x[x[:,4]>0,4]-1)-z[x[:,4]>0]))
    return ret
def getmarks(a):
    x=a[2::3]
    z={'D6':p.pick(x,x[:,12]/x[:,11],1e-6),'He10':p.pick(x,x[:,15]/x[-1,15],.10),'end':x[-1]}
    for t in [800,500,300,200,162,122,108,100,90,80,76.15,70,64,60,46]:
        z['T'+str(t)]=p.pick(x,x[:,1],t/1e3,False)
    return z
def comp(x,y):
    return dict(src_t=x[3],dst_t=y[3],dt=y[3]-x[3],src_keV=1e3*x[1],dst_keV=1e3*y[1],delta_keV=1.e3*(y[1]-x[1]),
                src_free=x[10],dst_free=y[10],free_ratio=y[10]/x[10],src_N=p.neutron(x),dst_N=p.neutron(y),N_ratio=p.neutron(y)/p.neutron(x),N_ppm=ppm(p.neutron(y),p.neutron(x)))
def weakint(a):
    # Stage derivatives of N, split algebraically. The 4 parts sum exactly to -n*lambda_np + p*lambda_pn.
    gamma=0.4358665215084589994
    w=np.array([-(6*gamma**2-16*gamma+1)/4,(6*gamma**2-20*gamma+5)/4,gamma])
    n,proton=a[:,10],a[:,11];N=p.neutron(a.T)
    u=np.stack([-weak0*N,weak0*(N-n),-(a[:,8]-weak0)*n,a[:,9]*proton],axis=1)
    t=a[:,5]*a[:,70]
    def quad(vals):return ((vals*t[:,None]).reshape(-1,3,4)*w[None,:,None]).sum(axis=1)
    z=a[2::3];stock=N[2::3]
    dN=quad(u)[1:];lo=stock[:-1];hi=stock[1:]
    # Secant slope of ln(N) over an accepted step converts the additive N budget to a log budget.
    dlog=np.divide(np.log1p((hi-lo)/lo),hi-lo,out=1/lo.copy(),where=hi!=lo)
    lnpart=dN*dlog[:,None]
    check=quad(u/N[:,None])[1:]
    B=np.vstack([np.zeros(4),np.cumsum(lnpart,axis=0)])
    C=np.vstack([np.zeros(4),np.cumsum(check,axis=0)])
    return z,stock,B,C
def pathint(record,v1,v2):
    z,N,B,C=record
    def readpoint(v):
        i=min(max(np.searchsorted(z[:,0],v[0]),1),len(z)-1)
        h=(v[0]-z[i-1,0])/(z[i,0]-z[i-1,0])
        a=N[i-1];b=N[i];c=p.neutron(v)
        f=np.log1p((c-a)/a)/np.log1p((b-a)/a) if b!=a else h
        return B[i-1]+f*(B[i]-B[i-1]),C[i-1]+h*(C[i]-C[i-1])
    y,t=readpoint(v1);x,u=readpoint(v2)
    return 1.e6*(x-y),1.e6*(u-t)
def job(item):
    tab,q=item
    known={r['id']:r for r in read('match_runs')if int(r['q'])==q and r['table']==tab}
    def known_id(m,l=1.,mode='raw',w='A',s=1):
        i=w+('+'if s==1 else '-')+'_'+str(m)+'_'+mode+'_'+str(l)+'_'+tab+'_'+str(q)
        return known[i]
    def key(m,l=1.,mode='raw',w='A',s=1):
        r=known_id(m,l,mode,w,s)
        return label(m,l,float(r['F']),w,s)
    k0=key(0)
    cases=[('raw',k0,key(m)) for m in (4,8,12,15)]+[('raw',key(12),key(15)),('raw',key(4),key(12))]
    cases += [('period',key(m),key(m,l))for m,l in product((0,4,8,12,15),(.5,2.))]
    cases += [('epoch',key(0,l),key(8,l))for l in (.5,2.)]
    cases += [('common_QD',k0,key(m,1.,'common'))for m in (4,8,12,15)]
    cases += [('common_QD',key(12,1.,'common'),key(15,1.,'common'))]
    cases += [('color_'+r['mode'],key(12,1.,'raw',r['word'],int(r['sign'])),key(15,1.,r['mode'],r['word'],int(r['sign'])))for r in read('match_color')if r['table']==tab and int(r['q'])==q]
    cases += [('period_own',key(m),key(m,l,'own'))for m,l in product((0,4,8,12,15),(.5,2.))]
    cases += [('half',k0,key(0,1.,'half'))]
    out=[];stocks=[];integ=[];ctrl=[]
    agreed={label(int(r['mask']),float(r['lam']),float(r['F']),r['word'],int(r['sign'])):np.array([float(r[k])for k in ['D5','Yp','Li10','Neff']]) for r in known.values()if r['mode'] in ('raw','dose','neff','common','own','half')}
    pre=dict(table=tab,q=q)
    for m in (0,4,8,12,15):
        y=c.compute('A',1,m,w=.02230,table=tab,q=q)[0]
        for eps in (-.01,.01):
            z=c.compute('A',1,m,w=.02230*(1+eps),table=tab,q=q)[0]
            assert y[3]==z[3]
            ctrl.append(dict(**pre,mask=m,delta=eps,**dict(zip(cols,ppm(z[:3],y[:3]))),**dict(zip(['slope_'+k for k in cols],np.log(z[:3]/y[:3])/np.log1p(eps)))))
    for no,(mode,s,d) in enumerate(cases):
        a,y=run(s,tab,q);b,v=run(d,tab,q)
        assert max(abs(ppm(y[:4],agreed[s])))<1.e-6
        assert max(abs(ppm(v[:4],agreed[d])))<1.e-6
        bt=run(d,tab,q,ref=a)[1];at=run(s,tab,q,ref=b)[1]
        f=ppm(v[:3],y[:3]);h=ppm(bt[:3],y[:3]);den=ppm(at[:3],y[:3])
        row=dict(**pre,case=no,mode=mode,word=s[0],sign=s[1],src=c.name(s[2]),dst=c.name(d[2]),src_period=s[3],dst_period=d[3],src_F=s[4],dst_F=d[4])
        A=getmarks(a);B=getmarks(b)
        r=dict(**row,src_Neff=y[3],dst_Neff=v[3],**comp(A['He10'],B['He10']),**density(a,b))
        for pref,z in [('total',f),('clock',h),('density',den),('mixed',f-h-den)]:
            r.update({pref+'_'+i:j for i,j in zip(cols,z)})
        if no<16:
            prev=[x for x in read('crossed') if x['table']==tab and int(x['q'])==q][no]
            assert max(abs(r[u]-float(prev[u]))for u in r.keys()&prev.keys() if u.startswith(('total_','clock_','density_','mixed_')))<1e-6
        for name in A:
            z=comp(A[name],B[name])
            dr=np.expm1(3*(B[name][68]-A[name][68])) if name.startswith('T') or name=='end' else ''
            stocks.append(dict(**row,point=name,**z,delta_rho_fraction=dr,delta_YminusN=f[1]-z['N_ppm'],delta_vac_ppm=-z['dt']*weak0*1.e6))
        if s[2]==0 and d[2]==8:
            m0=weakint(a);m1=weakint(b)
            path=['T800','T500','T300','T200','T162','T122','T108','T100','T90','T80','T76.15','T70','T64','T60','T46','end']
            for p0,p1 in list(zip(path,path[1:]))+[('T800','T200'),('T800','D6'),('T200','D6'),('D6','He10'),('T108','T76.15'),('T200','He10'),('He10','end'),('T800','end')]:
                i,j=pathint(m0,A[p0],A[p1]);k,l=pathint(m1,B[p0],B[p1])
                g0=comp(A[p0],B[p0]);g1=comp(A[p1],B[p1])
                ratio=g1['N_ppm']-g0['N_ppm'];dt=g1['dt']-g0['dt'];H=k-i
                integ.append(dict(**row,start=p0,stop=p1,delta_s=dt,total_ppm=ratio,**dict(zip(['vacuum','bound_credit','np_extra','pn'],H)),closure=ratio-sum(H),direct_quad_err=ratio-sum(l-j),time_model=-1.e6*dt*weak0,residual=ratio+1.e6*dt*weak0,effective_tau_s=-1.e6*dt/ratio,ratio_tau_s=-dt/(g1['N_ratio']-g0['N_ratio'])))
        out.append(r)
    return out,stocks,integ,ctrl
if __name__=='__main__':
    with ProcessPoolExecutor(2)as pool:
        v=list(pool.map(job,product('LR',(1600,3200))))
    for i,n in enumerate(['pairs','stocks','weak','omega']):
        z=[r for group in v for r in group[i]]
        write(n,z)
        print(n,len(z))

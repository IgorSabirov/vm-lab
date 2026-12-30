import os,sys,csv,json,ctypes as ct
from functools import lru_cache
from pathlib import Path
from itertools import product
import numpy as np
sys.path.insert(0,os.getcwd())
import engine as e
import coupling as c
from concurrent.futures import ProcessPoolExecutor
OUT=Path('../../results')
NATIVE=e.net
lib=ct.CDLL('./probe.so')
assert lib.init()
for f in ('setbirth','configure','profile'):
    getattr(lib,f).argtypes=getattr(e.net,f).argtypes
    getattr(lib,f).restype=getattr(e.net,f).restype
lib.record.argtypes=[ct.c_void_p,ct.c_int];lib.record.restype=None
lib.control.argtypes=[ct.c_int,ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_void_p];lib.control.restype=None
T0=float(np.load('data/thermal.npz')['T0'])
def write(file,rows):
    with (OUT/(file+'.csv')).open('w',newline='')as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def control(mode,z=None):
    if z is None: lib.control(mode,0,None,None,None);return
    idx=[0,68,7]
    arrays=[np.ascontiguousarray(z[:,i])for i in idx]
    lib.control(mode,len(z),*[a.ctypes.data for a in arrays])
def solve(m,lam=1.,q=1600,tab='L',F=1.,mode=0,ref=None,log=True,check=False,pulse=None):
    t,w,tot=c.series('A',1,m)
    if pulse is not None:t,w=pulse
    h=c.begin if m&8 else 0
    def run():return e.solve('A',w=.02230,F=F,lam=lam,q=q,table=tab,law=(t,w),birth=h,details=True)
    e.net=NATIVE
    if check:old,ko=run()
    e.net=lib
    a=np.zeros((3*(8*q+1990),72))if log else None
    control(mode,ref)
    lib.record(a.ctypes.data if log else None,len(a) if log else 0)
    y,kt=run()
    if check:
        assert not mode and np.array_equal(y,old) and np.array_equal(kt,ko)
    nst=lib.entries();lib.record(None,0);control(0);e.net=NATIVE
    if log:
        a=a[:nst]
        assert a.shape[0]>3*q and np.max(abs(a[:,1]*100/T0-a[:,2]))<1.e-12
        assert np.all(np.diff(a[:,3])>0) and np.all(a[:,1]==a[:,69]) if not mode else True
        if check:assert abs(a[-1,12]/a[-1,11]*1.e5-y[0])<1.e-10
    return a,y,t*lam,w*F,kt
def pick(a,values,x,up=True):
    l=np.flatnonzero((values[:-1]<x)&(values[1:]>=x))if up else np.flatnonzero((values[:-1]>x)&(values[1:]<=x))
    if not len(l):return None
    j=l[0]; t=(x-values[j])/(values[j+1]-values[j]);return a[j]+(a[j+1]-a[j])*t
def neutron(z):
    return z[10]+z[12]+2*z[13]+z[14]+2*z[15]+4*z[16]+3*z[17]
def frame(k,z,last):
    if z is None:return {**k,'T_keV':'','t_s':''}
    n,p,d,tr,he,al,li,be=z[10:18]
    return dict(**k,T_keV=z[1]*1000,t_s=z[3],H_s=z[4],dt_dx=z[5],rho_b=z[6],Tnu_T=np.exp(z[7]),weak_np=z[8],weak_pn=z[9],free_n=n,p=p,D_H=d/p,He4=4*al,frac_He4=al/last[15],Be7=be,frac_Be7=be/last[17],N=neutron(z),N_outside=neutron(z)-2*al,photo_per_s=z[54],photo_H=z[54]/z[4],photo_capture_flux=z[54]*d/(z[42]*n*p) if z[42]*n*p>0 else '',sector_fraction=z[71])
def marks(a):
    z=a[2::3];end=z[-1];ret={}
    for t in [800,200,162,122,113,100,90,84,80,75,70,65,64,61,60,55,50,46,40,30]:
        ret['T'+str(t)]=pick(z,z[:,1],t/1000,False)
    ret['weak_cross']=pick(z,(z[:,8]+z[:,9])/z[:,4],1,False)
    for exp in (6,5,4,3):ret['D1e-'+str(exp)]=pick(z,z[:,12]/z[:,11],10.**(-exp))
    for pct in (10,50,90,99):ret['He'+str(pct)]=pick(z,z[:,15]/end[15],pct/100.)
    ret['Dpeak']=z[np.argmax(z[:,12]/z[:,11])]
    ret['final']=end
    return ret
def observable(k,y):
    return {**k,**dict(zip('D5 Yp Li10 Neff mass Tmax Tmin Li_direct Be7 jump mis Tstart store'.split(),y))}
def case(job):
    tab,q,lam=job;table=[];tra=[];ages=[];rates=[];sums=[];tests=[]
    a0,y0,*_=solve(0,lam,q,tab,0.,check=True)
    for m in [0,4,8,12,15]:
        k=dict(table=tab,q=q,period=lam,mask=m,label=c.name(m))
        a,y,t,w,temp=solve(m,lam,q,tab,check=True)
        table.append(observable(k,y))
        stages=a[2::3];last=stages[-1];d=marks(a)
        for x,z in d.items():
            if z is None: assert x=="D1e-3",x
            tra.append(frame(dict(**k,point=x),z,last))
        N=[neutron(d[x]) for x in ['T200','D1e-4','final']]
        sums.append(dict(**k,pre=2*N[0],to_D=2*(N[1]-N[0]),after_D=2*(N[2]-N[1]),outside=-2*(N[2]-y[1]/2),Y=y[1],
               t_D=d['D1e-4'][3],t_08=d['T800'][3],t_weak=d['weak_cross'][3],t_He50=d['He50'][3],t_He90=d['He90'][3],N_D=d['D1e-4'][10]))
        assert abs(sum([sums[-1][x]for x in ('pre','to_D','after_D','outside')])-y[1])<1e-13
        if m&8 and t[0]>c.begin*lam:
            t=np.r_[c.begin*lam,t]; w=np.r_[0.,w];temp=np.r_[y[11],temp]
        for no,(ti,wt,kk) in enumerate(zip(t,w,temp)):
            j=np.argmin(abs(stages[:,3]-ti)); r=stages[j]
            assert abs(r[3]-ti)<1e-8 and abs(r[1]*1000-kk)<1.e-8
            b=frame(dict(**k,event=no,weight=wt,T9=r[2],t_input=ti,stored_keV=kk),r,last)
            ages.append(b)
            if q==3200:
                rates.append(dict(**k,event=no,t_s=r[3],T_keV=r[1]*1000,T9=r[2],weak_np=r[8],weak_pn=r[9],**{p+'_'+name:r[off+i] for p,off in [('f',18),('r',30),('fr',42),('rr',54)] for i,name in enumerate(e.ids)}))
        if q==3200 and tab=='L':
            use=(a[:,1]<=.18)&(a[:,1]>=.04)
            # Every call to evaluate() in band, no interpolation or thinning.
            np.savez_compressed(OUT/('stages_%s_%s.npz'%(str(lam).replace('.','p'),m)),T_T9_age_rho=a[use][:,[1,2,3,6]])
            if lam==1. and m in (0,15):np.savez_compressed(OUT/('fulltrace_%s.npz'%m),all72=a[use])
        if lam==1.:
            # Diagnostic only. Evaluate the effect of moving weak-table argument by the
            # change in log(Tnu/T) relative to zero source, in both directions.
            shift=np.interp(a[:,0],a0[:,0],a0[:,7])
            for mode in [2,3]:
                u=solve(m,lam,q,tab,mode=mode,ref=a0,log=False)[1]
                tests.append(dict(**k,stress=mode,max_dlog_Tnu_T=np.max(abs(a[:,7]-shift)),**dict(zip(['D','Y','Li'],1e6*np.log(u[:3]/y[:3])))))
    return table,tra,ages,rates,sums,tests
def estimate(job):
    tab,q,src,dst=job
    def g(x,z=None):return solve(x[0],x[1],q,tab,mode=int(z is not None),ref=z,log=z is None)
    a,y,*_=g(src);b,v,*_=g(dst)
    bt=g(dst,a)[1];at=g(src,b)[1]
    f=1e6*np.log(v[:3]/y[:3]);h=1e6*np.log(bt[:3]/y[:3]);den=1e6*np.log(at[:3]/y[:3])
    err=[]
    for u,z,base in [(src,a,y),(dst,b,v)]:
        err.append(max(abs(1.e6*np.log(g(u,z)[1][:3]/base[:3]))))
    assert max(err)<1.e-5,err
    ans={}
    for name,vals in [('total',f),('clock',h),('density',den),('mixed',f-h-den)]:
        for lbl,val in zip(['D','Y','Li'],vals):ans[name+'_'+lbl]=val
    return dict(table=tab,q=q,src=c.name(src[0]),dst=c.name(dst[0]),src_period=src[1],dst_period=dst[1],control_ppm=max(err),**ans)
def budget(raw):
    out=[]
    for t,q,l in product('LR',[800,1600,3200],[.5,1.,2.]):
        z={r['mask']:r for r in raw if (r['table'],r['q'],r['period'])==(t,q,l)}
        for a,b in [(0,8),(0,4),(4,12),(8,12),(12,15)]:
            v,u=z[b],z[a]
            d={k:v[k]-u[k]for k in ('pre','to_D','after_D','outside','Y','t_D','t_08','t_weak','t_He50','t_He90')}
            eff=-880*np.log(v['Y']/u['Y'])
            out.append(dict(table=t,q=q,period=l,src=c.name(a),dst=c.name(b),**{'delta_'+k:w for k,w in d.items()},delta_interval08=d['t_D']-d['t_08'],delta_intervalweak=d['t_D']-d['t_weak'],t_naive=eff))
    return out
if __name__=='__main__':
    with ProcessPoolExecutor(int(os.getenv('PROBE_JOBS','3')))as pool:
        rows=list(pool.map(case,product('LR',[800,1600,3200],[.5,1.,2.])))
        for i,key in enumerate(['thermal','markers','events','rates','stocks','weak']):
            v=[row for group in rows for row in group[i]]
            write(key,v)
            if key=='stocks':write('balance',budget(v))
        compare=[((0,1.),(m,1.))for m in (4,8,12,15)]+[((12,1.),(15,1.)),((4,1.),(12,1.))]+[((m,1.),(m,l))for m,l in product((0,4,8,12,15),(.5,2.))]
        jobs=[(t,q,a,b)for t,q in product('LR',[800,1600,3200])for a,b in compare]
        write('crossed',list(pool.map(estimate,jobs)))

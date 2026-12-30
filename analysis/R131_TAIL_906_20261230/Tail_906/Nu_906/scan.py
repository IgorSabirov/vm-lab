"""Regenerate the weak integrals for each density profile. No data fitting."""
from phase import *
from concurrent.futures import ProcessPoolExecutor
# Keep thermal radiative correction fixed at the high-resolution standard cache.
# Its separate instantaneous variant is compared in a second control.
stages=['id','qonly','time','clock','avg','electron','spec','alt','fixedavg','fixedspec','linx','transfer','commontransfer','linxavg','prtab','prinst','selfid']
def calculate(T,name,nodes=160,style='cubic',corr=True,alt=True):
    n=len(T); a,z,r=grid(T,name,3200,1)
    az,zz,rz=grid(T,'zero',3200,1)
    _,zi,ri=grid(T,'zero',3200,0)
    x,phot,e,mean=neutrino(T)
    shift=e/mean
    avg=np.exp(z); Te=avg*shift
    thermal_part=thermal(T) if corr else np.zeros((n,2))
    def run(u,is_shape=False,w=1.,parts=False):
        a=physics(T,u,nodes,is_shape,corr,style,w,parts)
        return a if parts else safeweak(a,thermal_part)
    obj={'avg':run(avg)}
    r0=run(Te,True,parts=True)
    obj['electron']=safeweak(sum(v for k,v in r0.items()if k!='SD'),thermal_part)
    obj['spec']=safeweak(sum(r0.values()),thermal_part)
    if alt:
        # Alternative sensitivity model. Scale the electron-flavour energy
        # excess relative to the mean and the zero-moment shape by the ratio
        # of comoving heating between the mask and zero-source history.
        xx=np.log(T0/T)
        u=np.expm1(4*(a-xx+z));v=np.expm1(4*(az-xx+zz))
        ratio=np.divide(u,v,out=np.ones(n),where=v>1.e-10)
        assert ratio.min()>.8 and ratio.max()<1.2
        obj['alt']=run(avg*(1+ratio*(shift**4-1))**.25,True,ratio)
        obj['s']=ratio
    obj['tr']=np.column_stack((a,z,r,Te))
    if name=='zero':
        obj['id']=run(np.exp(zi))
        obj['selfid']=safeweak(physics(T,np.exp(zi),nodes),thermal(T,'id'))
        obj['prtab']=safeweak(cache(T,'hi'),thermal_part)
        obj['prinst']=safeweak(cache(T,'id'),thermal(T,'id'))
    return obj
def save(data,T,path):
    np.savez_compressed(path,T=T,**{m+'__'+k:x for m,a in data.items()for k,x in a.items()})
def loadcurves(path):
    data={m:{}for m in sc}
    with np.load(path)as z:
        for k in z.files:
            if k!='T':
                m,b=k.split('__');data[m][b]=z[k]
        return z['T'],data
def args(T,d,m,stage,q):
    zero=d['zero'];a=d[m];b=dict(name=m,q=q)
    def wh(y):return dict(**b,weak=y)
    if stage=='linx':return b
    if stage=='transfer':return dict(**wh(a['spec']/zero['avg']),kind='ratio')
    if stage=='commontransfer':return dict(**wh(zero['spec']/zero['avg']),kind='ratio')
    if stage=='linxavg':return dict(**wh(a['avg']/zero['avg']),kind='ratio')
    if stage in ('id','selfid'):return dict(**wh(zero[stage]),heat=0.)
    if stage in ('fixedavg','fixedspec'):return wh(zero[stage[5:]])
    if stage in ('prtab','prinst'):return wh(zero[stage])
    if stage=='clock':return wh(zero['id'])
    if stage in ('qonly','time'):
        # qonly = change only rho_b, time = change only dt/dx.
        oldrho=grid(T,m,q,0)[2]
        newrho=grid(T,m,q,1)[2]
        only=stage=='qonly'
        return dict(**wh(zero['id']),heat=float(not only),rho=3*(newrho-oldrho)*(1 if only else -1))
    return wh(a[stage])
def row(m,q,stage,tag,T,d,table='L',scheme='A'):
    k=args(T,d,m,stage,q)
    v=solve(**k,table=table,scheme=scheme)
    return dict(tag=tag,name=m,q=q,stage=stage,table=table,scheme=scheme,F=sc[m][1],**vec(v[:3]),Neff=v[3],mass=v[4],Tmax=v[5],Tmin=v[6],jump=v[9],shoot=v[10])
def one(m):
    T=temperatures(801)
    d=calculate(T,m)
    print('computed',m,flush=True)
    return m,d
def runnetwork(m):
    res=[]
    for q in [800,1600,3200]:
        for stage in (stages if q==3200 else stages[:12]+['linxavg']):
            res.append(row(m,q,stage,'primary',T,DATA))
    for tab,scheme in [('L','R'),('R','A')]:
        for stage in ['id','clock','avg','electron','spec','alt','linx','transfer','fixedspec','fixedavg','linxavg']:
            res.append(row(m,3200,stage,'primary',T,DATA,tab,scheme))
    print('net',m,flush=True)
    return res
if __name__=='__main__':
    N=int(os.getenv('JOBS','4'))
    T=temperatures(801)
    with ProcessPoolExecutor(N)as p:DATA=dict(p.map(one,sc))
    save(DATA,T,OUT/'weak.npz')
    with ProcessPoolExecutor(N)as p:wr('network',(x for job in p.map(runnetwork,sc)for x in job))

"""Re-evaluate witnesses and recompute the spectral term with unmodified Slice_906 functions."""
from analysis import *
from scipy.special import expit,eval_laguerre,roots_legendre
from scipy.interpolate import make_interp_spline
from phase import W,Config,ME,TAU,fn,K as kelvin
import hashlib,ast
def live_Slice():
    src=(ROOT/'slice.py').read_bytes()
    assert hashlib.sha256(src).hexdigest()=='38864a1afe82425ee45d7cede255855adf3847e5a39809a009353900f1d0d55c'
    a=ast.parse(src)
    a.body=[u for u in a.body if isinstance(u,(ast.FunctionDef,ast.ClassDef)) and u.name in ['fit2','Spectrum','spectra']]
    assert len(a.body)==3
    ns=dict(globals(),grid=p.Y,tab=p.nt,tTab=p.TT,S0=make_interp_spline(-np.log(p.TT),p.nt),
            S1=make_interp_spline(np.log(p.nt[:,0]),p.nt[:,6:]),K=kelvin)
    exec(compile(a,'slice.py','exec'),ns)
    return ns['spectra']
def prelaw(s,g):
    vals=defaultdict(int)
    for row in trial(s,g):
        for t,d in row:
            if t:vals[t]+=d
    a=sorted(vals)
    return np.array(a),np.array([vals[t]/4608 for t in a])
def pre(s,g,f):
    k=args(f,0,0,1600,law=prelaw(s,g))
    return run(k,weak(ratio(bg(k),801)))
def independent(x):
    f,t,d=x
    k=args(f,t,d,3200);b=bg(k);n=801
    r=ratio(b,n)
    full=direct(r);thermal=direct(r,dist=False)
    parts,_=live_Slice()(c.temperatures(n),r,160,False)
    orig=np.maximum(thermal+parts['live'],1e-25)
    yy=[run(k,w) for w in [thermal,full,orig,weak(r)]]
    th,sp,sl,fast=yy
    ans=dict(F=f,t=t,E=d,keV=sp['Tmax'],Neff=sp['Neff'])
    for tag in ['Y','D5','Li10']:
        ans[tag+'_th']=th[tag]
        ans[tag+'_slice']=sl[tag]
        ans[tag+'_S']=1e6*math.log(sl[tag]/th[tag])
        ans[tag+'_interp_err_logppm']=1e6*math.log(fast[tag]/sp[tag])
        ans[tag+'_slice_err_logppm']=1e6*math.log(sp[tag]/sl[tag])
    return ans
def rates(f,t,d,age):
    k=args(f,t,d,3200)
    b=bg(k)
    x=float(np.interp(age,b[:,3],b[:,0]))
    H=float(np.interp(x,b[:,0],b[:,4]/b[:,6]))
    T=c.T0*np.exp(-x);T9=100*np.exp(-x)
    w=weak(ratio(b,801))
    wk=np.exp(CubicSpline(xgrid(801),np.log(w))(x))
    return dict(F=f,t=t,E=d,age=age,keV=1000*T,H_s=H,T9=T9,weak_np=wk[0],weak_pn=wk[1],
                **{name:np.interp(T9,e.grid,row) for name,row in zip(e.ids,e.L)})
def checks():
    G=list(vectors(-1))
    zero=(0,)*24
    assert all(np.array_equal(a,b)for a,b in zip(prelaw(-1,zero),prelaw(-1,G[13])))
    assert all(np.array_equal(a,b)for a,b in zip(prelaw(-1,zero),cp.series('B',-1,12)[:2]))
    rows=[];before=[]
    for fi in ['histories','fine','radau']:
        q=read(fi+'.csv')[0]
        db=database(fi+'.csv')
        for f in (1.,32.):
            a=tensor(-1,db[f])
            for j in [7,14,23]:
                g=G[j-1]
                m=contrast(a,g)
                rows.append(dict(run=fi,F=f,ID='M%02d'%j,q=q['q'],n=q['n'],method=q['scheme'],**m))
                if fi=='histories':
                    b=pre(-1,zero,f);u=pre(-1,g,f)
                    before.append(dict(F=f,ID='M%02d'%j,D0pre=b['D5'],Dpre=u['D5'],rel_pre=u['D5']/b['D5']-1,**m))
    save('convergence.csv',rows);save('prepost.csv',before)
    t=cp.markers['1111',5]
    save('clock.csv',[rates(f,t,d,a)for f,d in [(0,0),(1,2),(1,3),(1,4),(1,5),(32,5)]for a in [t,177.]])
    with ProcessPoolExecutor(max_workers=4)as pool:
        cases=[(0,t,0)]+[(1.,t,d) for d in [2,3,4,5]]+[(32.,t,5),(64.,t,5)]
        save('spectra.csv',list(pool.map(independent,cases)))
    hs=read('histories.csv')
    print('histories',len(hs),'max errors',[(k,max(float(r[k])for r in hs)) for k in ('mass','jump','mis')])
    print('max direct logppm error',max(abs(float(v))for r in read('spectra.csv')for k,v in r.items()if '_err_' in k))
    assert max(abs(float(v))for r in read('spectra.csv')for k,v in r.items()if '_err_' in k)<.001
if __name__=='__main__':checks()

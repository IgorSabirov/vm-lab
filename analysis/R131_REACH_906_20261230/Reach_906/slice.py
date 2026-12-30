"""Numerical counterfactuals for R131. GPL-3.0-or-later, see the included upstream licenses.
Run: OPENBLAS_NUM_THREADS=1 python3 -B slice.py path/to/Tail_906 new-output
"""
from pathlib import Path
import os,sys,csv,math,time
import numpy as np
from scipy.special import expit,eval_laguerre,roots_legendre
from scipy.interpolate import CubicSpline, make_interp_spline
from concurrent.futures import ProcessPoolExecutor
start=time.time()
tail=Path(sys.argv[1]).resolve()
out=Path(sys.argv[2]).resolve()
out.mkdir(exist_ok=True,parents=True)
sys.path.insert(0,str(tail))
sys.argv=[sys.argv[0],str(tail/'Nu_906'),str(out)]
import windows as win
from phase import W,Config,ME,TAU,fn,K
C=win.C
grid=np.loadtxt(tail/'Nu_906/transport/NEVOGrid.csv',delimiter=',')
tab=np.loadtxt(tail/'Nu_906/transport/NEVOPRIMAT.csv',delimiter=',')
tTab=ME*tab[:,1]/tab[:,0]
S0=make_interp_spline(-np.log(tTab),tab)
S1=make_interp_spline(np.log(tab[:,0]),tab[:,6:])
def emit(name,rows):
    with (out/(name+'.csv')).open('w',newline='') as dest:
        f=csv.DictWriter(dest,fieldnames=list(rows[0]),lineterminator='\n')
        f.writeheader(); f.writerows(rows)
def fit2(d,e):
    # Match both moments with a common (neutrino and antineutrino) FD shape.
    y=grid[None,:]
    weight=grid*np.exp(grid)/(440*eval_laguerre(440,grid))**2
    mat=weight[:,None]*np.stack([grid**2,grid**3],axis=-1)
    goals=((1+d)*expit(-y))@mat
    b=1/e.copy()
    xi=np.zeros_like(b)
    for _ in range(5):
        p=expit(xi[:,None]-b[:,None]*y)
        r=p*(1-p)
        jac=np.stack([r@mat,(-y*r)@mat],axis=-1)
        dx,db=np.linalg.solve(jac,(goals-p@mat)[:,:,None])[:,:,0].T
        xi+=dx;b+=db
    err=np.max(np.abs((expit(xi[:,None]-b[:,None]*y)@mat)/goals-1))
    assert err < 1e-12
    return xi,b,err
class Spectrum:
    """Spline in y after time interpolation; a separate quadrature for the energy projection."""
    def __init__(self,d,e):
        self.e=e[:,None]
        self.co=CubicSpline(grid,d,axis=1).c
        self.proj=0.
        v,w=roots_legendre(10)
        y=((grid[1:]+grid[:-1])[:,None]+np.diff(grid)[:,None]*v).ravel()[None,:]*.5
        weights=(np.diff(grid)[:,None]*w).ravel()*.5*y[0]**3
        u=y/self.e
        fg=expit(-u)
        self.proj=((self(u)@weights)/((u*fg*(1-fg))@weights))[:,None]
    def __call__(self,u):
        y=u*self.e
        idx=np.clip(np.searchsorted(grid,y,side='right')-1,0,len(grid)-2)
        h=y-grid[idx]
        c=self.co[:,idx,np.arange(len(self.e))[:,None]]
        delta=((c[0]*h+c[1])*h+c[2])*h+c[3]
        fd=expit(-u)
        raw=(1+delta)*expit(-y)-fd-self.proj*u*fd*(1-fd)
        return np.where((y>=grid[0])&(y<=grid[-1]),raw,0.)
def spectra(T,ratio,g,full):
    # Archived Te/Tgamma and thermal rates. Reintegrate SD in both directions.
    profiles=S0(-np.log(np.clip(T,tTab[-1],tTab[0])))
    x,e,mu,tau=profiles[:,[0,2,3,4]].T
    ds=S1(np.log(x))
    live=Spectrum(ds,e)
    fixed=Spectrum(np.broadcast_to(tab[-1,6:],ds.shape),np.full_like(e,tab[-1,2]))
    xi,b,err=fit2(ds,e)
    if full:direct=Spectrum(profiles[:,6:],e)
    cfg=Config(True)
    context=W._build_rate_context([T,T*ratio],cfg)
    Q=context.Q/context.me
    assert 2.52<Q<2.54
    # Assemble the spectral part directly. p is the charged-lepton momentum / m_e.
    v,w=roots_legendre(g)
    edge=np.sqrt(Q**2-1.)
    xgam=ME/T[:,None]
    xmax=np.maximum(7.,30./xgam)
    def panel(lo,hi):
        return (lo+(hi-lo)*(1+v)*.5,(hi-lo)*w*.5)
    pa,wa=panel(np.zeros_like(xgam),edge)
    pb,wb=panel(edge,xmax)
    p=np.c_[pa,pb]; dp=np.c_[wa,wb]
    E=np.hypot(1.,p)
    beta=p/E
    pieces={}
    def acc(name,col,r):
        if name not in pieces: pieces[name]=np.zeros((len(T),2))
        pieces[name][:,col]+=np.sum(r,axis=1)
    for col,s in enumerate([1,-1]):
        for sign in [1,-1]:
            l=sign*E
            h=l-s*Q
            u=np.abs(h)*xgam/ratio[:,None]
            common=(dp*p**2*expit(l*xgam)*h**2*np.sign(h)*
                 W.RadCorrResum(beta,np.abs(h),E,cfg)*W._fermi_stat(context,s,sign,beta)/
                 (fn()*TAU))*(T[:,None]>=tTab[-1])
            value=common*live(u)
            acc('live',col,value)
            acc('fixed',col,common*fixed(u))
            pair=expit(xi[:,None]-b[:,None]*e[:,None]*u)-expit(-u)
            acc('fit2',col,common*pair)
            if full:
                acc('direct_T',col,common*direct(u))
                # Three weak reaction pairs. The CT-conjugate terms are assigned by signs.
                # n+nu<->p+e-, p+antinu<->n+e+, neutron beta decay and inverse.
                nu=s*h>0
                capture=(~nu)&(s*l<0)
                for group,mask in [('nu',nu),('anti_capture',capture),('beta',(~nu)&(~capture))]:
                    acc(group,col,np.where(mask,value,0.))
                if sign==1 and s==-1:acc('anti_in',col,value)
                acc('node',col,np.where((u*e[:,None]>=4.73)&(u*e[:,None]<4.97),value,0.))
    if full:
        assert np.max(abs(pieces['live']-pieces['nu']-pieces['anti_capture']-pieces['beta'])/
                      (abs(pieces['live'])+1e-12))<1e-8
    gain=(e**4+mu**4+tau**4-3)/(np.sum(tab[-1,2:5]**4)-3)
    pieces['gain_fixed']=pieces['fixed']*gain[:,None]
    pieces['gain_live']=pieces['live']*gain[:,None]
    pieces['gain_e_fixed']=pieces['fixed']*((e**4-1)/(tab[-1,2]**4-1))[:,None]
    return pieces,err
def solve_one(m,r0,r1,q=3200,scheme='A',table='L',cuts=True,track=False):
    n=len(r0)
    edges=np.log(C.T0/np.array([.8,.2]))
    # Same 16 additional nodes as Tail, with both integrators.
    add=np.log(C.T0*1000/np.array([2000.,1200.,1000.,800.,600.,400.,300.,200.,150.,122.,100.,80.,64.,46.,30.,20.]))
    sp=np.ascontiguousarray(CubicSpline(np.linspace(0,C.XEND,n),np.c_[np.log(r1),np.zeros(n)]).c.transpose(1,2,0))
    tr=np.empty((8*q+2600,10))
    def one(lo,hi,history=False):
        win.lib.window(sp.ctypes.data,lo,hi,tr.ctypes.data,len(tr),add.ctypes.data,len(add))
        ans=C.solve(m,q=q,scheme=scheme,table=table,weak=r0)
        rr=tr[:win.lib.count_y()]
        abund=win.analyze(rr[-1,2:])[[0,1,2,7]]
        assert np.max(abs(abund[:3]*[1e5,1.,1e10]-ans[:3]))<1e-10
        if history:return rr.copy()
        return abund.copy()
    if track:return one(0.,C.XEND,True)
    a=one(0.,0.);b=one(0.,C.XEND)
    def log(u,v):return 1e6*np.log(u/v)
    full=log(b,a)
    parts=[a,b,full]
    if cuts:
        def below(x):
            h=one(0.,x);c=one(x,C.XEND)
            return .5*(log(c,a)+log(b,h)),h,c
        a8,h8,c8=below(edges[0]);a2,h2,c2=below(edges[1])
        parts.extend([full-a8,a8-a2,a2,h8,c8,h2,c2])
    return parts
keys=['D','Y','Li','He3']
def row(a,pre=''):
    return dict(zip((pre+k for k in keys),a))
def main_job(task):
    m,g=task
    T=win.T
    d=win.d[m]
    full=(g==160 and m in ['H','QD'])
    pieces,err=spectra(T,d['tr'][:,3],g,full)
    r0=d['electron']
    r=lambda v:np.maximum(r0+v,1.e-25)
    def sim(w,**kw):return solve_one(m,r0,w,**kw)
    rows=[];raw=[];controls=[];peaks=[];groups=[]
    if g==160:
        pieces['archive']=d['spec']-r0
        pieces['history_gain']=pieces['live']*d['s'][:,None]
        if full:
            pieces['null']=0*r0
            np.savez_compressed(out/(m+'_rates.npz'),T=T,base=r0,**pieces)
    for kind,v in pieces.items():
        if kind in ('nu','anti_capture','beta','node','anti_in'):continue
        if g!=160 and kind not in ['live','fixed','gain_fixed','fit2']:continue
        rates=r(v)
        for q,s,tab in ([(3200,'A','L'),(1600,'A','L'),(800,'A','L'),(3200,'R','L'),(3200,'A','R')] if full and kind in ['live','fixed','gain_fixed','fit2'] else [(3200,'A','L')]):
            key=dict(name=m,g=g,q=q,scheme=s,table=tab,model=kind)
            parts=sim(rates,q=q,scheme=s,table=tab)
            a,b,L,hot,mid,cold=parts[:6]
            assert np.max(abs(hot+mid+cold-L))<1e-9
            rows.append(dict(**key,**row(L),**row(hot,'hot_'),**row(mid,'mid_'),**row(cold,'cold_')))
            for tag,z in zip(['base','all','above800','below800','above200','below200'],parts[:2]+parts[6:]):
                raw.append(dict(**key,switch=tag,**row(z)))
            if kind=='null':assert np.max(abs(L))==0
            if kind=='live' and g==160 and q==3200 and s=='A' and tab=='L':
                base=sim(d['spec'],cuts=False)[2]
                for k,x,z in zip(keys,L,base):
                    controls.append(dict(**key,channel=k,reference=z,measured=x,error=x-z,abs_error=abs(x-z),
                                   rel_error=(x-z)/z,tol=.001,ok=int(abs(x-z)<.001),moments_error=err))
                assert abs(L[1]-base[1])<.001,(L,base)
            if kind=='live' and g==160:
                tr=sim(rates,q=q,scheme=s,table=tab,track=True)
                # Quadratic interpolation near max D in the logarithmic mesh.
                y=tr[:,4]; j=np.argmax(y)
                ii=slice(j-1,j+2);xx=tr[ii,0]-tr[j,0]
                A,B,_=np.polyfit(xx,y[ii],2)
                delta=-B/(2*A)
                assert A<0 and xx[0]<=delta<=xx[-1]
                tpk=1e3*C.T0*np.exp(-tr[j,0]-delta)
                tsec=np.polyval(np.polyfit(xx,tr[ii,1],2),delta)
                ref=next(z for z in win.R if z['name']==m and z['q']==str(q) and z['scheme']==s and z['table']==tab and z['stage']=='spec')
                inj=float(ref['Tmax'])
                def at(kev,k):return np.interp(np.log(C.T0*1e3/kev),tr[:,0],tr[:,k])
                peaks.append(dict(**key,first_keV=inj,last_keV=ref['Tmin'],peak_keV=tpk,grid_peak_keV=1e3*C.T0*np.exp(-tr[j,0]),
                     peak_s=tsec,first_s=at(inj,1),peak_Dn=y[j],first_Dn=at(inj,4),Xn_first=at(inj,2),Xn800=at(800,2),Xn200=at(200,2),Y_first=4*at(inj,7)))
    if full:
        # Each chosen sub-integral vs its complement. These are separate bipartitions.
        for part in ['nu','anti_capture','beta','node','anti_in','fit2']:
            v=pieces[part]
            complement=sim(r(pieces['live']-v),cuts=False)[2]
            own=sim(r(v),cuts=False)[2]
            both=sim(r(pieces['live']),cuts=False)[2]
            half=(own+both-complement)/2
            groups.append(dict(name=m,group=part,**row(half),**row(both-half,'rest_'),**row(own,'only_'),**row(complement,'complement_')))
    print(m,g,'seconds',round(time.time()-start,2),[(z['model'],round(z['Y'],6)) for z in rows if z['q']==3200 and z['scheme']=='A' and z['table']=='L'],flush=True)
    return rows,raw,controls,peaks,groups
if __name__=='__main__':
    tasks=[(m,g)for g in (160,80,320)for m in (['H','QD','MH','VQMH_neff','H_equal','zero'] if g==160 else ['H','QD'])]
    with ProcessPoolExecutor(int(os.environ.get('JOBS',2))) as pool:
        res=list(pool.map(main_job,tasks))
    for i,n in enumerate(['windows','states','checks','peaks','groups']):
        emit(n,[row for item in res for row in item[i]])
    data=sum([r[0]for r in res],[])
    ctr=[]
    for src,dst in [('QD','H'),('MH','VQMH_neff'),('QD','H_equal')]:
        for v in data:
            if v['name']!=dst:continue
            meta=['g','q','scheme','table','model']
            u=next((z for z in data if z['name']==src and all(v[k]==z[k] for k in meta)),None)
            if u is not None:
                ctr.append(dict(src=src,dst=dst,**{k:v[k] for k in meta},**{k:v[k]-u[k] for k in u if k not in meta+['name']}))
    emit('contrasts',ctr)

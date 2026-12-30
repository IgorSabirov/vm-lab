"""Dedicated integration panels in y, with boundaries transformed to electron p.
GPL-3.0-or-later. Same arguments as slice.py. Run after it.
"""
from slice import *
from scipy.special import loggamma
def coulomb(r,b,cfg):
    if r<0:return 1.
    # At very small velocity exp(pi alpha/b) and |Gamma|^2 individually
    # overflow or underflow. Combine their logarithms before exponentiation.
    a=cfg.alphaem
    G=np.sqrt(1-a*a)-1
    ell=cfg.hbar*cfg.clight/(cfg.me*cfg.MeV)
    z=(np.log(4*(1+G/2))+2*G*np.log(2*cfg.radproton*b/ell)
         -2*loggamma(3+2*G)-G*np.log1p(-b*b)
         +np.pi*a/b+2*loggamma(1+G+1j*a/b).real)
    return np.exp(z)
cuts=[0.,2.5,4.73,4.97,5.,8.,12.,36.]
def build(task):
    name,g=task
    T=win.T
    ratio=win.d[name]['tr'][:,3]
    profile=S0(-np.log(np.clip(T,tTab[-1],tTab[0])))
    e=profile[:,2]
    ds=S1(np.log(profile[:,0]))
    live=Spectrum(ds,e)
    fixed=Spectrum(np.broadcast_to(tab[-1,6:],ds.shape),np.full_like(e,tab[-1,2]))
    cfg=Config(True)
    ctx=W._build_rate_context([T,T*ratio],cfg)
    Q=ctx.Q/ctx.me
    t=T[:,None]/ME
    cm=t*ratio[:,None]/e[:,None]
    vmax=np.maximum(7.,30.*t)
    v,w=roots_legendre(g)
    # The two weak directions share the same kinematic domains.
    def panel(ya,yb):
        sums=np.zeros((2,len(T),2))
        for r,eta in [(1,1),(1,-1),(-1,1)]:
            # E_charged = r * Q + eta * y * Tcm/m_e
            def endpoint(y):
                E=r*Q+eta*y*cm
                return np.minimum(vmax,np.sqrt(np.maximum(E,1.)**2-1))
            pa,pb=endpoint(ya),endpoint(yb)
            mid=(pa+pb)*.5
            hw=abs(pb-pa)*.5
            p=np.where(hw>0.,mid+v*hw,1.)
            E=np.hypot(1,p)
            h=np.where(hw>0,abs(E-r*Q),1.)
            beta=p/E
            u=h/(ratio[:,None]*t)
            co=p**2*h**2*hw*w*W.RadCorrResum(beta,h,E,cfg)*coulomb(r,beta,cfg)/(fn()*TAU)
            co*=T[:,None]>=tTab[-1]
            value=np.stack([live(u)*co,fixed(u)*co],axis=0)
            for k,s in enumerate([1,-1]):
                sums[:,:,k]+=np.sum(value*(eta*r*s*expit(r*s*E/t)),axis=2)
        return sums
    parts=np.stack([panel(a,b)for a,b in zip(cuts,cuts[1:])])
    assert np.isfinite(parts).all()
    z=np.load(out/(name+'_rates.npz'))
    base=z['base']
    storage=np.empty((8*3200+2600,10))
    def val(rate):
        win.lib.window(None,0.,0.,storage.ctypes.data,len(storage),storage.ctypes.data,0)
        return C.solve(name,weak=np.maximum(rate,1e-25))[:3]
    rows=[];checks=[]
    for label,rate,shifts in [('live',base,parts[:,0]),('fixed',base,parts[:,1]),
                                 ('fixed_minus_live',base+sum(parts[:,0]),parts[:,1]-parts[:,0])]:
        full=sum(shifts)
        if label=='fixed_minus_live':compare=C.delta(val(base+z['fixed']),val(base+z['live']))
        else:compare=C.delta(val(base+z[label]),val(base))
        lo,hi=val(rate),val(rate+full)
        total=C.delta(hi,lo)
        acc=np.zeros(3)
        for i,cut in enumerate(cuts[1:]):
            if i==len(cuts)-2:cum=total
            else:
                delta=sum(shifts[:i+1])
                up,down=val(rate+delta),val(rate+full-delta)
                cum=.5*(C.delta(up,lo)+C.delta(hi,down))
            rows.append(dict(name=name,g=g,model=label,low=cuts[i],high=cut,**C.vec(cum-acc),**C.vec(cum,'cumulative_')))
            acc=cum
        checks.append(dict(name=name,g=g,model=label,**C.vec(total),**C.vec(compare,'ref_'),**C.vec(total-compare,'error_')))
    print(name,g,'split integral',[(r['model'],float(r['Y']),float(r['error_Y']))for r in checks],flush=True)
    return rows,checks
if __name__=='__main__':
    with ProcessPoolExecutor(int(os.environ.get('JOBS',3))) as pool:
        data=list(pool.map(build,[(m,g) for g in [16,32,64] for m in ['H','QD']]))
    for j,file in enumerate(['bands','bands_check']):
        emit(file,[r for block in data for r in block[j]])

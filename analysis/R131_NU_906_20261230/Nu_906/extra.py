"""Non-additive weak effects and controls. Temperatures in MeV."""
from scan import *
from scipy.optimize import brentq
def kernel(m):
    T,d=loadcurves(OUT/'weak.npz')
    # A weak rate consists of a relaxation rate and a stationary neutron fraction.
    def mix(a,b):return b*(a.sum(axis=1)/b.sum(axis=1))[:,None]
    out=[]
    x=d[m];ref=d['zero']
    for label,a,b in [('Tnu',ref['avg'],x['avg']),('shape',x['electron'],x['spec']),('nu_total',ref['avg'],x['spec']),('spectrum_response',ref['spec'],x['spec'])]:
        u,v,c,w=[solve(m,weak=r)for r in [a,b,mix(b,a),mix(a,b)]]
        D=delta(v,u);S=delta(c,u);F=delta(w,u);I=D-S-F
        out.append(dict(name=m,mode=label,**vec(D),**vec(S,p='sum_'),**vec(F,p='fraction_'),**vec(I,p='mixed_'),**vec(S+I/2,p='sym_sum_'),**vec(F+I/2,p='sym_fraction_')))
    records=[]
    # Vary amplitude of a measured correction in the electron-neutrino distribution.
    norm={'id':solve(m,heat=0,weak=ref['id']),'selfid':solve(m,heat=0,weak=ref['selfid'])}
    all_cases=[]
    def at(v):
        rate=(1-v)*x['electron']+v*x['spec']
        return solve(m,weak=rate)
    for v in [0.,.25,.5,.75,1.]:
        y=at(v);all_cases.append(y)
        for k,base in norm.items():records.append(dict(name=m,ref=k,alpha=v,**vec(delta(y,base))))
    roots=[]
    for k,base in norm.items():
        if (all_cases[0][1]-base[1])*(all_cases[-1][1]-base[1])<0:
            fun=lambda v:1e6*np.log(at(v)[1]/base[1])
            root=brentq(fun,0.,1.,xtol=2.e-10);res=fun(root)
        else:root=res=''
        roots.append(dict(name=m,ref=k,root=root,residual=res))
    # Correct both competing temperature tables with the same CCRTh cache resolution.
    old_th=thermal(T); alternate=thermal(T,'std')
    vals=[]
    for tab in ['hi','std']:
        correction=old_th if tab=='hi' else alternate
        def rev(r):return np.maximum(r+(correction-old_th)/TAU,1e-25)
        a=norm['selfid']
        n0=solve(m,heat=0,weak=ref['prinst'])
        b=solve(m,weak=safeweak(cache(T,tab),correction))
        for k in ['avg','electron','spec']:
            y=solve(m,weak=rev(x[k]))
            vals.append(dict(name=m,ccrth=tab,mode=k,**vec(delta(y,a)),**vec(delta(b,n0),p='cache_')))
    return out,records,roots,vals

def matched():
    T,d=loadcurves(OUT/'weak.npz')
    for a,b in [('QD','H_equal'),('MH','VQMH_neff'),('M','VQM_neff')]:
        old=sc[b];m,f=old
        target=solve(a,heat=0,record=True)
        def ne(z):return (z[-1,7]+z[-1,9])/(.875*(4/11)**(4/3))
        def obj(f):
            sc[b]=(m,f)
            return ne(solve(b,heat=0,record=True))-ne(target)
        d0=obj(f)
        f0=brentq(obj,.5,1.6,xtol=2.e-14)
        err=obj(f0)
        u=solve(a,heat=0,weak=d['zero']['selfid'])
        v=solve(b,heat=0,weak=d['zero']['selfid'])
        sc[b]=old
        w=solve(b,heat=0,weak=d['zero']['selfid'])
        x=solve(a,weak=d[a]['spec']);y=solve(b,weak=d[b]['spec'])
        yield dict(src=a,dst=b,F1=f,F0=f0,dN_fixed=d0,dN_rematch=err,**vec(delta(v,u),p='id_rematch_'),**vec(delta(w,u),p='id_fixed_'),**vec(delta(y,x),p='spec_'),**vec(delta(y,x)-delta(v,u),p='change_'),**vec(delta(y,x)-delta(w,u),p='change_fixed_'))
if __name__=='__main__':
    with ProcessPoolExecutor(int(os.getenv('JOBS','4')))as pool:rows=list(pool.map(kernel,list(sc)))
    for j,k in enumerate(['weak_split','alpha','alpha_roots','thermal_cache']):wr(k,(x for vals in rows for x in vals[j]))
    wr('rematch',matched())

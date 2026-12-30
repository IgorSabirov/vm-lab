"""Control the energy moments, equilibrium and the normalization of the weak sector."""
from scan import *
from scipy.integrate import quad
def calc():
    T,d=loadcurves(OUT/'weak.npz')
    s=[]
    for name in sc:
        a,z,r,te=d[name]['tr'].T
        B0=bg(name,3200,0);B=bg(name,3200,1)
        q0=grid(T,name,3200,0)
        for h,b in [(0,B0),(1,B)]:
            active=b[-1,9]/(.875*(4/11)**(4/3));dr=b[-1,7]/(.875*(4/11)**(4/3))
            s.append(dict(name=name,heat=h,F=sc[name][1],age_s=b[-1,3],Tnu_by_T=np.exp(b[-1,2]),Neutrinos=active,Source=dr,Neff=active+dr,Tcm_ratio=np.exp(b[-1,1]+b[-1,2]-XEND)))
    wr('neff',s)
    s=[]
    for name in sc:
        tt=np.array([8.,3.,2.,1.,.8,.5,.3,.2,.122,.108,.08,.06,.046,.02,.01])
        full=grid(tt,name,3200,1);inst=grid(tt,name,3200,0)
        for j,t in enumerate(tt):
            b=full[:,j];a=inst[:,j]
            s.append(dict(name=name,MeV=t,z_mean=np.exp(b[1]),z_inst=np.exp(a[1]),dlz=b[1]-a[1],aTnu=np.exp(b[1]+b[0])*t/T0,eta_ratio_Q_on_off=np.exp(3*(b[2]-a[2])),rho_ratio_to_zero=np.exp(3*(b[2]-grid(tt,'zero',3200,1)[2,j]))))
    wr('background',s)
    m=[]
    for style in ['linear','cubic']:
        for ts in np.array_split(T,4):
            ze,_,fnc,a,c=getshape(ts,style=='linear')
            for t,ee,g,h in zip(ts,ze,a,c):
                if t>=TT[-1]:
                    m.append(dict(style=style,T_MeV=t,z_e=ee,energy_error_before_ppm=4e6*g,energy_error_after_ppm=1.e6*h if style=='cubic' else 4.e6*g))
    wr('moments',m)
    # Equilibrium detailed balance in the static-nucleon Born limit.
    nodes=np.array([3.,1.,.8,.5,.2,.12,.08])
    k=physics(nodes,np.ones(len(nodes)),corr=False)
    eq=[]
    for t,(u,v)in zip(nodes,k):
        er=math.exp(-(CONST.mn-CONST.mp)/t)
        eq.append(dict(T=t,pn_over_np=v/u,expected=er,relative_error=(v/u)/er-1))
    assert max(abs(r['relative_error'])for r in eq)<1.e-10
    wr('equilibrium',eq)
    # Independent Born calculation in electron energy. All energies in units of the electron mass.
    def explicit(t,z,sign,truncated=False):
        x=ME/t;delta=sign*(CONST.mn-CONST.mp)/ME
        def kernel(E):
            def chi(e):
                v=e-delta
                return v*v*expit(e*x)*expit(-v*x/z)
            return E*math.sqrt(E*E-1)*(chi(E)+chi(-E))
        return quad(kernel,1,abs(delta),epsabs=1e-25,epsrel=3e-11)[0]+quad(kernel,abs(delta),math.sqrt(1+max(7.,30./x)**2) if truncated else np.inf,epsabs=1e-25,epsrel=3e-11)[0]
    zz=np.exp(grid(nodes,'H',3200,1)[1])
    ka=physics(nodes,zz,320,corr=False)
    checks=[]
    for t,z,kv in zip(nodes,zz,ka):
        for vx,sign in zip(kv,[1,-1]):
            val=explicit(t,z,sign)/fn(False)
            same=explicit(t,z,sign,True)/fn(False)
            checks.append(dict(T=t,z=z,sgn=sign,GL=vx,quad=val,relative=vx/val-1,matched=same,rel_matched=vx/same-1))
    wr('born',checks)
    # Compare directly on the released weak-rate grid. Above 0.06 MeV to avoid vanishing pn.
    G,U,V=np.loadtxt(next(sd.glob('nTOp_7e3a*'))).T
    sel=(G/K>.06)&(G/K<T0);t=G[sel]/K
    x,phot,e,mean=neutrino(t)
    cache0=np.c_[U[sel],V[sel]]
    arr=[]
    for style in ['linear','cubic']:
        rec=physics(t,e/phot,160,True,style=style)
        for T1_,y,y0 in zip(t,rec,cache0):
            arr.append(dict(style=style,T_MeV=T1_,np=y[0],pn=y[1],cache_np=y0[0],cache_pn=y0[1],np_log_ppm=1e6*np.log(y[0]/y0[0]),pn_log_ppm=1e6*np.log(y[1]/y0[1])))
    wr('cache_control',arr)
    # Numerical amount of the regularization used at very low temperature.
    out=[]
    for m in ['zero','H','MH','VQMH_neff']:
        for k in ['avg','electron','spec']:
            val=d[m][k]
            mask=val[:,1]==1.e-25
            alt=val.copy();alt[mask,1]=1.e-34
            x=solve(m,weak=val);y=solve(m,weak=alt)
            out.append(dict(name=m,stage=k,num_floored=sum(mask),hottest_T=max(T[mask]),**vec(delta(y,x))))
    wr('floor',out)
if __name__=='__main__':calc()

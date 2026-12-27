"""Six-parameter trust-region Gauss–Newton fit with nonlinear ACT profile at each point.
No archived vectors, gradients, spectra or reference optima enter the primary search.
The 13-run central stencil is shared by the two data sets for each radiation history.
Only exact CLASS predictions can be retained. Coordinates and step norms are standardized.
"""
import sys,os,json,csv,time,math,hashlib
from pathlib import Path
import numpy as np
from numpy.polynomial.polynomial import polyroots,polyval
from scipy.optimize import least_squares
from concurrent.futures import ThreadPoolExecutor
from forward import E,PL,CENTER,SCALE,CASES,NEFF,out,base,start,keys,design,solve,log
LO=(np.array(PL['lower'])-CENTER)/SCALE
HI=(np.array(PL['upper'])-CENTER)/SCALE
modes=['noee','lowee']
treat=lambda m:'smooth' if m=='lowee' else None
def profile(v):
    raw=v[E.np:E.np+E.na]
    cols=np.column_stack([E.a.X_data*(i==0)-raw*(E.powers==i) for i in range(3)])
    g=cols.T@E.a.fisher@cols
    c=np.array([sum(g[i,j] for i in range(3) for j in range(3) if i+j==k) for k in range(5)])
    opts=[.5,1.5]+[float(z.real) for z in polyroots(c[1:]*np.arange(1,5)) if abs(z.imag)<1e-9 and .5<z.real<1.5]
    return min(opts,key=lambda t:polyval(t,c))
def chi(v,m):
    w=E.residual(v,profile(v),treat(m))
    return float(w@w)
def details(c,m,x,v,grid='fine'):
    cal=profile(v); vals=E.values(v,cal,treat(m))
    pp,yp,k=keys(c,x,grid)
    wb,wc,H,ns,amp,tau=CENTER+SCALE*x
    ve=v[E.ee_slice]
    assert np.min(ve)>=0 and np.max(ve)<E.grid[-1]
    return dict(case=c,mode=m,key=k,grid=grid,Neff=NEFF[c],omega_b=wb,omega_c=wc,H0=H,n_s=ns,
        ln_1e10_As=amp+2*tau,tau=tau,Yp=yp,YHe=pp['YHe'],yp2=cal,**vals,sum=sum(vals.values()),
        lowE_smooth=E.values(v,cal,'smooth')['lowE'],lowE_step=E.values(v,cal,'step')['lowE'],
        DM_over_rd=v[E.bao_slice][0],DH_over_rd=v[E.bao_slice][1])
def push(f,obj):
    f.parent.mkdir(exist_ok=True,parents=True)
    tmp=f.with_suffix('.tmp');tmp.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n');tmp.replace(f)
def modelstep(x,v,J,m,radius):
    lo=np.maximum(-radius,LO-x);hi=np.minimum(radius,HI-x)
    assert (lo<hi).all()
    def fun(dx):
        approx=v+J@dx
        return E.residual(approx,profile(approx),treat(m))
    r=least_squares(fun,np.zeros(6),bounds=(lo,hi),ftol=2e-12,xtol=1e-10,gtol=1e-7,max_nfev=65)
    u=r.x
    sv=np.linalg.svd(r.jac,compute_uv=False)
    assert sv[-1]>1.e-5
    return u,dict(predicted_gain=chi(v,m)-float(r.fun@r.fun),predicted_step=u.tolist(),nfev=r.nfev,
                  solver_code=r.status,optimality=r.optimality,singular_values=sv.tolist(),rank=int(np.linalg.matrix_rank(r.jac)))
def stencil(c):
    d=design(c);h=np.array(PL['initial_stencil'])
    v=np.array([solve(c,x) for x in d])
    J=((v[1:7]-v[7:])/h[:,None]/2).T
    return d[0],v[0],J
def update(J,dx,dv):
    return J+np.outer(dv-J@dx,dx)/(dx@dx+0.015**2)
def search(c,m,x0,v0,J0,label='primary',rounds=5):
    dest=out/label/(c+'_'+m+'.json')
    x=x0.copy();v=v0.copy();J=J0.copy();radius=4.25 if label=='primary' else 1.0
    trace=[];start0=details(c,m,x,v);stop='budget'
    def save(cond):
        u,nxt=modelstep(x,v,J,m,radius)
        push(dest,dict(case=c,mode=m,label=label,start=start0,steps=trace,final=details(c,m,x,v),
            x=x.tolist(),next_model=nxt,stop=cond))
        np.savez_compressed(dest.with_suffix('.npz'),x=x,J=J,v=v)
    save('active')
    rejects=0
    for it in range(rounds):
        u,pr=modelstep(x,v,J,m,radius)
        if it>=2 and pr['predicted_gain']<0.0005:stop='model < 0.0005';break
        alpha=1.0 if not rejects else .5
        y=x+u*alpha
        assert np.all(y>=LO-1e-9) and np.all(y<=HI+1e-9)
        w=solve(c,y)
        old=chi(v,m);new=chi(w,m);gain=old-new
        take=bool(gain>1e-10)
        trace.append(dict(iteration=it,**pr,fraction=alpha,from_key=keys(c,x)[2],proposal=details(c,m,y,w),
                     x=y.tolist(),exact_gain=gain,accepted=take))
        log(label,c,m,it,'gain %.7f model %.7f current %.8f'%(gain,pr['predicted_gain'],min(old,new)),take)
        J=update(J,y-x,w-v)
        if take:
            x=y;v=w;rejects=0
        else:
            rejects+=1;radius*=.6
        save('active')
        if it>=1 and rejects>=2:stop='two rejections';break
        if it>=1 and pr['predicted_gain']<.005 and abs(gain)<.004:stop='small step';break
    save(stop)
    return x,v,J
def primary(c,m):
    x,v,J=stencil(c)
    return search(c,m,x,v,J)
if __name__=='__main__':
    workers=int(sys.argv[1])
    needed=[(c,d) for i in range(13) for c in CASES for d in [design(c)[i]]]
    if len(sys.argv)>2 and sys.argv[2]=='--wait':
        def on_ready(t):
            c,m=t
            paths=[out/'runs'/keys(c,x)[2]/'done.json' for x in design(c)]
            while not all(p.is_file() for p in paths):time.sleep(3)
            return primary(c,m)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            list(pool.map(on_ready,[(c,m) for m in modes for c in CASES]))
        sys.exit(0)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(lambda a:solve(*a),needed))
        list(pool.map(lambda a:primary(*a),[(c,m) for m in modes for c in CASES]))

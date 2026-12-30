"""Independent BH1 check using ln(age), explicit dust and radiation and a free T at birth."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from math import pi, exp,expm1,log,sqrt
from grid import *
z=np.load('data/thermal.npz')
T0,T1,H0=map(float,[z['T0'],z['T1'],z['norm']])
c=CubicSpline(np.linspace(0,log(T0/T1),4096),z['coeff'])
g=pi*pi/15.
def check(job):
    w,s,m=job
    y,k,t,b,units=compute(w,s,m,q=3200,w=.02230)
    start=begin;R=sum(b);cold=.75*.2928/1.175*R
    t0=(1.5/T0*10.75**(-.25))**2
    # x, ln(a), ln(T_nu/T), rho_rad, rho_vacuum, rho_matter (in MeV^4).
    def rhs(v,z):
        x,a,l,r,vac,dust=z
        T=T0*exp(-x);u=exp(4*l)
        cf=c(x);nu=7*pi*pi/40*u
        H=H0*sqrt(T**4*(cf[0]+nu)+r+vac+dust)
        q=-T**5*(cf[3]*expm1(9*l)+cf[4]*u*expm1(l))
        xp=(3*H*cf[1]+q)/cf[2]
        return exp(v)*np.array([xp,H,xp-H+q/(4*nu),-4*H*r,0.,-3*H*dust])
    def advance(a,h,state):
        if a==h:return state
        q=solve_ivp(rhs,[log(a),log(h)],state,method='DOP853',rtol=3e-11,atol=[1e-13]*3+[1e-28]*3,max_step=.15)
        assert q.success
        return q.y[:,-1]
    xs=as0=.5*log(start/t0)
    for i in range(32):
        scale=g*(T0*exp(-xs))**4
        st=advance(t0,start,[0.,0.,0.,scale*(cold+.75*R)*exp(4*as0),scale*R/4,0.])
        if max(abs(st[0]-xs),abs(st[1]-as0))<4e-10:break
        xs,as0=st[:2]
    else:raise ValueError((w,s,m,st,xs,as0))
    st[3:]=[scale*cold,0.,scale*R]
    err=[];cap=[];last=start;cum=0.
    for time,amount,keV in zip(t,b,k):
        st=advance(last,time,st)
        err.append(1000*T0*exp(-st[0])/keV-1.)
        u=st[1]-as0
        dr=amount*scale*exp(-3*u)
        st[5]-=dr;st[3]+=dr
        new=cum+amount/R*exp(u)
        cap.append((4/3)*(pi*pi*4/(30*1.175))**.25*(new**.75-cum**.75)-amount/R)
        cum=new;last=time
    result=[w,s,m,max(abs(np.array(err))),abs(st[5]/scale),abs(st[3]*exp(4*u)/scale/y[12]-1),min(cap)]
    assert max(result[3:6])<1e-7 and result[6]>0, result
    return result
if __name__=='__main__':
    with ProcessPoolExecutor(workers)as pool:
        rows=list(pool.map(check,product('AB',signs,[8,12,15])))
    e.write('independent','word sign mask err_T_rel residual_dust err_rad_rel entropy_margin_min',rows)
    print(np.max(np.array([r[3:6]for r in rows]),axis=0))

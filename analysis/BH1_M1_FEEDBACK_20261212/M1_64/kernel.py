import pandas as pd
from model import *
from scipy.integrate import solve_ivp,cumulative_trapezoid,simpson
from scipy.signal import find_peaks
from scipy.optimize import brentq
R=root/'results'
kernels=[];summary=[]
for c in ('A','C'):
 W,e=prep(8192,c)
 h=W[0];t0=e[-1,1];v0=prep(8192,'A')[1][-1,2]
 def data(t,q,v):
    s=math.tanh(20*v)
    z=q*s
    a=math.tanh(20*z+3.84);b=math.tanh(20*z-5.46)
    mol=2.255e-5
    i=(t+t0)/h;k=int(i);u=(W[k+1]+(W[k+2]-W[k+1])*(i-k))/1.3
    d=mol*s*20*(b*b-a*a)
    F=(mol*s*(a-b)-3e-6*v-.0012*u*math.cos(q)-.0002428*9.81*math.sin(q))/J
    Fq=(s*d+.0012*u*math.sin(q)-.0002428*9.81*math.cos(q))/J
    Fv=(20*(1-s*s)*(mol*(a-b)+q*d)-3e-6)/J
    return F,Fq,Fv,-d/J
 def mech(t,y):return y[1],data(t,*y)[0]
 def event(t,y):return y[0]
 event.direction=1
 s=solve_ivp(mech,(0,.58),[0,v0],events=event,dense_output=True,method='DOP853',rtol=3e-12,atol=1e-14,max_step=.00035)
 P=s.t_events[0][-1];V=s.y_events[0][-1,1]
 def adj(t,y):
    _,q,v,_=data(t,*s.sol(t))
    return -q*y[1],-y[0]-v*y[1]
 a=solve_ivp(adj,(P,0),[-1/V,0],dense_output=True,method='DOP853',rtol=3e-12,atol=1e-14,max_step=.00045)
 tc=np.linspace(0,P,12001);tc0=tc[abs(s.sol(tc)[1])<.15];t=np.unique(np.r_[tc,(tc0[:,None]+np.arange(1,24)*P/12000/24).ravel()]);K=a.sol(t)[1]*np.array([data(u,*y)[-1] for u,y in zip(t,s.sol(t).T)])
 m=simpson(K,x=t)
 w=cumulative_trapezoid(abs(K),t,initial=0)
 quant=np.interp([.05,.5,.95],w/w[-1],t)
 slow=lambda τ:simpson(K*(-np.expm1(-t/τ)),x=t)/m
 half=brentq(lambda τ:slow(τ)-.5,.001,1)
 peaks=find_peaks(abs(K),prominence=max(abs(K))*.1,distance=300)[0]
 print(c,P,m,quant,half, t[peaks],K[peaks])
 kernels.append(pd.DataFrame(dict(case=c,t=t,K=K)))
 summary.append([c,P,V,m,*quant,half])
pd.concat(kernels).to_csv(R/'kernel.csv',index=False)
pd.DataFrame(summary,columns='case P v7 dP_da q05 q50 q95 tau_half'.split()).to_csv(R/'window.csv',index=False)
df=pd.read_csv(R/'relaxation.csv');z=df[(df.case=='matched')&(abs(df.a-at)<1e-10)].copy()
z['linear_ns']=[-2*at*1e9*np.mean([simpson(x.K*(-np.expm1(-x.t/tau)),x=x.t) for x in kernels]) for tau in z.tau]
z['error_ns']=z.linear_ns-z.M_ns
print(z.error_ns.abs().max())
z.to_csv(R/'kernel_check.csv',index=False)

from model import *
from scipy.optimize import brentq,root as solve
from scipy.integrate import solve_ivp
import pandas as pd
def point(v,a,dt=1.e-4):
    return cycle(U,0,v,a,a,step=dt)
def derivative(v,a,eps=1.e-4,dt=1.e-4):
    return (point(v+eps,a,dt)[1]-point(v-eps,a,dt)[1])/(2*eps)
rows=[]
for eps,dt in [(2.e-4,2.e-4),(1.e-4,1.e-4),(5.e-5,5.e-5)]:
 def residual(x):
    v,a=x
    return point(v,a,dt)[1]-v,derivative(v,a,eps,dt)-1
 sol=solve(residual,[4.6,.406],tol=1e-9)
 v,a=sol.x;assert max(abs(np.array(residual(sol.x))))<1e-7
 P=point(v,a,dt)[0]
 rows.append([eps,dt,v,a,a/at,P,*residual(sol.x)])
df=pd.DataFrame(rows,columns='dv dt v a g P G Gv'.split())
df.to_csv(root/'results/fold.csv',index=False)
print(df,flush=True)
vc,ac=v,a
def aug(v,a):
    def rhs(t,state):
        q,u,_=state
        s=math.tanh(20*u);p=s*q-a
        j=math.tanh(20*(p+.192));k=math.tanh(20*(p-.273))
        M=2.255e-5*s*(j-k)
        Mv=2.255e-5*20*(1-s*s)*(j-k+s*20*q*(k*k-j*j))
        return [u,(M-.0002428*9.81*math.sin(q)-3e-6*u)/J,(Mv-3e-6)/J]
    def event(t,state):return state[0]
    event.direction=1
    sol=solve_ivp(rhs,(0,.61),[0,v,0],method='DOP853',rtol=3e-12,atol=1e-14,max_step=.0008,events=event)
    dv=sol.y_events[0][-1,1]-v
    return dv,math.exp(sol.y_events[0][-1,2])
def fold(x):
    v,a=x
    dv,s=aug(v,a)
    return dv,s-1
r=solve(fold,[vc,ac],tol=1e-9);assert np.linalg.norm(fold(r.x))<1e-7
print('divergence',r.x,r.x[1]/at,fold(r.x))
pd.DataFrame([[*r.x,r.x[1]/at,*fold(r.x)]],columns='v a g G Gv'.split()).to_csv(root/'results/fold_dop.csv',index=False)
rows=[]
for a in [0,at*.5,at,2*at,10*at,100*at,.01,.05,.1,.2,.3,.34,.36,.38,.39,.395,.40,.402,ac-1.e-3,ac-1.e-4,ac-1.e-5,ac-1.e-6,ac-1.e-7]:
    F=lambda v:point(v,a)[1]-v
    v=brentq(F,vc,8.,xtol=1e-12)
    P=point(v,a)[0];dv,lam=aug(v,a)
    rows.append([v,a,a/at,P,derivative(v,a),lam,math.exp(-P/.005),dv,score(v,v,v)])
df=pd.DataFrame(rows,columns='v a g P mu_v mu_DOP mu_alpha residual_DOP D'.split())
df.to_csv(root/'results/floquet.csv',index=False)
print(df.iloc[[0,2,-2,-1]].to_string(index=False))
da=1e-5;dv=1e-3
F=lambda v,a:point(v,a)[1]-v
Ga=(F(vc,ac+da)-F(vc,ac-da))/(2*da)
Gvv=(F(vc+dv,ac)+F(vc-dv,ac)-2*F(vc,ac))/dv**2
print('fold Ga, Gvv',Ga,Gvv)
assert Ga<0 and Gvv<0 and df.mu_v.max()<1 and np.max(np.abs(df.mu_DOP-df.mu_v))<1e-5

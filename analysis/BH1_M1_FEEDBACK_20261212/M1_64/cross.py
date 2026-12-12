from model import *
import pandas as pd
from scipy.integrate import solve_ivp
df=pd.read_csv(root/'results/ticks.csv',float_precision='round_trip')
rows=[]
for c in ['AC','CA']:
 W,S=prep(8192,c[0])
 h=W[0];tm=S[-1,1]
 past=S[:,2].copy().tolist()
 mem=prep(8192,c[1])[1]
 for k in (0,2): past[k]=mem[k,2]
 past[5]=prep(8192,'A')[1][-1,2]
 angle=0
 for n in range(6,10):
    v=past[-1];delta=2.2521081932179547*past[-4]**2+(.94250965-.97797416587227193*2.2521081932179547)*past[-6]**2-v*v
    cmd=at if delta<=0 else -at
    def rhs(u,x):
        q,p=x
        i=(u+tm)/h;j=int(i)
        f=(W[j+1]+(W[j+2]-W[j+1])*(i-j))/1.3
        shift=cmd+(angle-cmd)*math.exp(-u/.005)
        s=math.tanh(20*p);t=q*s-shift
        E=4.51e-5*s*(1/(1+math.exp(-40*(t+.192)))-1/(1+math.exp(-40*(t-.273))))
        return p,(E-3.e-6*p-.0002428*9.81*math.sin(q)-.0012*f*math.cos(q))/J
    def event(t,y):return y[0]
    event.direction=1
    res=solve_ivp(rhs,(0,.59),[0,v],events=event,method='DOP853',rtol=4e-13,atol=2e-14,max_step=h*1.7)
    P=res.t_events[0][-1];tm+=P
    past.append(res.y_events[0][-1,1])
    angle=cmd+(angle-cmd)*math.exp(-P/.005)
    z=df[(df.N==8192)&(df.test=='main')&(df.case==c)&(df.tick==n+1)].iloc[0]
    rows.append([c,n+1,P,past[-1],1e9*(P-z.P),past[-1]-z.v])
pd.DataFrame(rows,columns='case tick P v err_ns err_v'.split()).to_csv(root/'results/cross.csv',index=False)

from model import *
import pandas as pd
W,e=prep(8192,'A');v=e[5,2]
fields=[(prep(8192,c)[0],prep(8192,c)[1][5,1],v) for c in 'AC']
def P(x):return cycle(*x)[0]
P0=np.mean([P(x) for x in fields])
def M(x,a,tau=0):
    def one(y):return cycle(*x,alpha=y if not tau else 0,target=y,tau=tau or .005)[0]
    return one(-a)-one(a)
rows=[]
for name,which in [('matched',fields)]+[(str(s),[(U,0.,s)]) for s in [5,6,7.086105,8,9]]:
    p=np.mean([P(x) for x in which])
    for a in ([1.e-5,at,2.5e-4,1.e-3] if name=='matched' else [at]):
        fast=np.mean([M(x,a) for x in which])
        for τ in [.001,.002,.005,.01,.025,.05,.1,.25,.5,1.,2.,5.,10.]:
            tau=τ*p/P0
            m=np.mean([M(x,a,tau) for x in which])
            rows.append([name,a,p,τ,tau,p/tau,m*1e9,fast*1e9,m/fast,-math.expm1(-p/tau),1+tau*math.expm1(-p/tau)/p])
df=pd.DataFrame(rows,columns='case a P reference_tau tau P_tau M_ns Mfast_ns phi end mean'.split())
df.to_csv(root/'results/relaxation.csv',index=False)
base=df[df.case=='matched']
print(base[base.a==at][['tau','M_ns','Mfast_ns','phi','end','mean']].to_string(index=False))
print('max amplitude scatter',base.groupby('reference_tau').phi.agg(lambda x:x.max()-x.min()).max())
print('scatter velocities',df[df.a==at].groupby('reference_tau').phi.agg(lambda x:x.max()-x.min()))

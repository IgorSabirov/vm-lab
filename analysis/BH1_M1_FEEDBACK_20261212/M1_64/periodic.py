from model import *
from scipy.optimize import brentq
import pandas as pd
def forced(word,a,x,dt=1.e-4):
 alpha=a*(1-2*int(word[-1]))
 out=[]
 for c in word:
    desired=a*(1-2*int(c))
    y=cycle(U,0.,x,alpha,desired,step=dt)
    out.append([x,alpha,int(c),desired,y[0],y[1],y[2]])
    x,alpha=y[1:3]
 return np.array(out)
data=[];rows=[]
for a,word in [(.215,'10000'),(.25,'10000'),(.28,'10000'),(.4,'11000'),(.41,'11001')]:
 for step in (1e-4,5e-5):
    V=7.1
    def map5(v):return forced(word,a,v,step)[-1,5]
    for i in range(12):V=map5(V)
    try: v=brentq(lambda x:map5(x)-x,V-.25,V+.25,xtol=1.e-12)
    except ValueError: continue
    orbit=forced(word,a,v,step)
    epsilon=step
    mu=(map5(v+epsilon)-map5(v-epsilon))/(2*epsilon)
    ds=[]
    for i in range(5):
       now=orbit[i,0]
       D=score(now,orbit[(i-5)%5,0],orbit[(i-3)%5,0])
       ds.append(D)
       rows.append([a,step,word,i,*orbit[i],D,int(D>0)])
    margins=np.array(ds)*np.array([2*int(b)-1 for b in word])
    data.append([a,step,word,v,orbit[-1,5]-v,orbit[-1,6]-orbit[0,1],mu,min(margins),sum(orbit[:,4])])
df=pd.DataFrame(data,columns='a dt word v mismatch_v mismatch_alpha mu min_signed_margin duration'.split())
df.to_csv(root/'results/periodic.csv',index=False)
pd.DataFrame(rows,columns='a dt word index v alpha b target P vnext alphaNext D measured_b'.split()).to_csv(root/'results/periodic_detail.csv',index=False)
print(df,flush=True)
cases=[]
for cc in ('AA','AC','CA','CC'):
 z=chain(4096,cc,.25,step=1.e-4)
 word=''.join(str(int(x)) for x in z[:,7])
 print(cc,word)
 cases.append([cc,.25,word,z[-1,11]])
pd.DataFrame(cases,columns=['case','a','word','v70']).to_csv(root/'results/other_basins.csv',index=False)

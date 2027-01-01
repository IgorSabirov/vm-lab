from model import *
import pandas as pd,itertools
r=root/'results'
runs=[]
for n,what,a,step,tweak,mode in [(n,'main',at,7e-5,'','normal') for n in (1024,2048,4096,8192)]+[(2048,'deep',at,7e-5,'deep','normal'),(8192,'fine',at,3.5e-5,'','normal'),(8192,'root',astar,7e-5,'','normal')]+[(8192,x,at,7e-5,'',x) for x in ('zero','keep','reset','centred','once')]:
 for case in ['AC','CA','AA','CC'] if what in ('main','zero') else ('AC','CA'):
    a0=chain(n,case,a,step=step,tweak=tweak,mode=mode)
    df=pd.DataFrame(a0,columns=names)
    df.insert(0,'case',case);df.insert(0,'test',what);df.insert(0,'N',n)
    runs.append(df)
tab=pd.concat(runs)
tab.to_csv(r/'ticks.csv',index=False)
out=[]
for (n,what),df in tab.groupby(['N','test']):
 x=df[df.case=='AC'];y=df[df.case=='CA']
 for k in range(len(x)):
    a=x.iloc[k];b=y.iloc[k]
    out.append(dict(N=n,test=what,tick=k+7,delta_P_ns=(b.P-a.P)*1e9,delta_v=b.v-a.v,b_AC=int(a.bit),b_CA=int(b.bit),D_AC=a.D,D_CA=b.D))
 print(n,what, np.round([(y.iloc[k].P-x.iloc[k].P)*1e9 for k in (0,1,2,63)],7),''.join(map(str,x.bit.astype(int))))
pd.DataFrame(out).to_csv(r/'differences.csv',index=False)
sel=tab[(tab.N==8192)&(tab.test=='main')]
print('energy error',tab.error.abs().max(),sel.groupby('case').error.sum())
cost=[]
for cc in ['AC','CA','AA','CC']:
 h=sel[(sel.case==cc)]
 zero=tab[(tab.N==8192)&(tab.test=='zero')&(tab.case==cc)]
 for L in (1,64):
    x=h.iloc[:L];y=zero.iloc[:L]
    c=dict(case=cc,intervals=L)
    for name in ['P','Wesc','Wfield','Q','dK','error','loss_per_k']:
        c[name]=x[name].sum();c['diff_'+name]=x[name].sum()-y[name].sum()
    c['diff_balance']=c['diff_dK']-(c['diff_Wesc']+c['diff_Wfield']-c['diff_Q'])
    cost.append(c)
pd.DataFrame(cost).to_csv(r/'energy.csv',index=False)
slices=[];factors=[]
for n in (2048,4096,8192):
 z=tab[(tab.N==n)&(tab.test=='main')&(tab.tick==8)]
 a,b=[z[z.case==q].iloc[0] for q in ['AC','CA']]
 X=[a,b];entries={}
 for i,j,k in itertools.product(range(2),repeat=3):
    field=['A','C'][i]
    v=X[j].v_start;alpha=X[k].alpha_start;t=X[i].time_start
    y=cycle(prep(n,field)[0],t,v,alpha,at)
    entries[i,j,k]=y[0]*1e9
    slices.append(dict(N=n,field=field,origin_v=['AC','CA'][j],origin_alpha=['AC','CA'][k],v7=v,alpha7=alpha,P8=y[0],command=at,D_AC=score(v,a.old5,a.old3),D_CA=score(v,b.old5,b.old3)))
 for m,key in enumerate(['field','speed','angle']):
    increments=[]
    for perm in itertools.permutations(range(3)):
        u=[int(perm.index(j)<perm.index(m)) for j in range(3)]
        old=entries[tuple(u)];u[m]=1;increments.append(entries[tuple(u)]-old)
    factors.append(dict(N=n,term=key,mean_ns=np.mean(increments),min_ns=min(increments),max_ns=max(increments)))
pd.DataFrame(slices).to_csv(r/'substitutions.csv',index=False)
pd.DataFrame(factors).to_csv(r/'factors.csv',index=False)

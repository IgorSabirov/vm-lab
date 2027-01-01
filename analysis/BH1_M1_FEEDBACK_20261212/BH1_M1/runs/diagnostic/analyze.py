import sys,json
from pathlib import Path
import numpy as np,pandas as pd
from glob import glob
root=Path(sys.argv[1])
out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
def raw(p):return np.loadtxt(p,delimiter=',',skiprows=1)
def load(tag):
    a=raw(root/(tag+'.signal'));t=raw(root/(tag+'.ticks'));s=np.loadtxt(root/(tag+'.stat'))
    return a,t,s
D=1.7175358711063665
r=[];events=[];baselines=[]
def start(v,threshold=0):
    i=np.flatnonzero(abs(v)>threshold)
    return int(i[0]) if len(i) else None
def first(v,threshold):
    k=start(v,threshold)
    return k+1 if k!=None else np.nan
for md in ('shot','rec','off','bare'):
 for N in (512,1024,2048,4096,8192):
    tag=f'{md}_{N}_'
    if not (root/(tag+'A.signal')).exists():continue
    a,t,s=load(tag+'A')
    ref=np.loadtxt(root/'ref_6.25e-06') if (root/'ref_6.25e-06').is_file() else None
    if md=='bare' and ref is not None:
        print('bare',N,1e6*np.max(abs(t[:,1]-ref)),1e6*(t[1,1]-ref[1]))
    for p in sorted(root.glob(tag+'*.signal')):
        name=p.stem[len(tag):]
        b,u,z=load(p.stem)
        assert (b[:,0]==a[:,0]).all()
        pre=b[:,0]<D-2*z[0]
        if not np.array_equal(a[pre],b[pre]): print("pre",p.stem, np.max(abs(a[pre]-b[pre]),axis=0),b[np.flatnonzero((a[pre]!=b[pre]).any(axis=1))[0],0])
        if name=='C0':assert np.array_equal(a,b) and np.array_equal(t,u)
        if md=='off':assert np.array_equal(t[:,:3],u[:,:3])
        k=start(b[:,3]-a[:,3])
        early=abs(b[:,0]-D).argmin()
        n=min(len(t),len(u))//2
        ts,vs=u[1:2*n:2,1:3].T
        dt=(ts-t[1:2*n:2,1])*1e6
        dv=vs-t[1:2*n:2,2]
        dper=np.diff(np.r_[0,dt])
        wrel=np.max(abs(b[:,5:7]-a[:,5:7]),axis=0)/np.max(abs(a[:,5:7]),axis=0) if md!='bare' else [0,0]
        one=np.flatnonzero(a[:,0]<=t[0,1])
        assert np.array_equal(a[one],b[one])
        r.append(dict(mode=md,N=N,setting=name,packet_J=z[1],err_J=z[2],wave_err_J=z[3],tfirst=b[k,0] if k!=None else np.nan,echoPsi=wrel[0],echoU=wrel[1],tk_1ns=first(dt,.001),tk_1us=first(dt,1),max_dt_us=max(abs(dt)),argmax=np.argmax(abs(dt))+1,max_dperiod_us=max(abs(dper)),v_pass=max(abs(dv)),last_dt_us=dt[-1],first3=max(abs(dt[:3])),inside_J=u[-1,8],peak_J=z[0]))
        for j in range(n):events.append(dict(mode=md,N=N,setting=name,tick=j+1,t=ts[j],v=vs[j],dt_us=dt[j],dperiod_us=dper[j],dv=dv[j],intensity_change=dv[j]/vs[0]))
df=pd.DataFrame(r).drop(columns=['peak_J'])
df.to_csv(out/'responses.csv',index=False,float_format='%.14g')
ev=pd.DataFrame(events).rename(columns={'intensity_change':'dv_normalized'})
ev.to_csv(out/'ticks.csv',index=False,float_format='%.14g')
print(df[df.N==df.N.max()].drop(columns=['N','packet_J','err_J','wave_err_J','first3']).to_string(index=False))
print(df[['err_J','wave_err_J','first3']].max())
print(df[(df['mode']=='shot') & (df.setting.isin(['B','C0.1','C0.3']))].to_string(index=False))

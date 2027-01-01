from model import *
import subprocess as sp,tempfile,sys,pandas as pd
from noise import prior,reading,d0,base,sd
p=root/'results'
f=np.load(p/'noise_raw.npz');x=f['jitter'];res=f['trajectories']
ans=[]
with tempfile.TemporaryDirectory() as d:
 d=Path(d);sp.run(['g++','-O3','-ffp-contract=off',str(root/'waves/wave.cpp'),'-o',str(d/'test')],check=True)
 for k,c in enumerate(['A','C']):
    for j in np.argsort(abs(x[:,k,0]))[-4:]:
        drift=d0 if k else 0
        z=x[j,k]
        cmd=['./test','shot','2048',str(.45*k),str(drift),str(z[0]),'7.4','4.7']
        sp.run(cmd,cwd=d,check=True)
        w=np.fromfile(d/'shot.incident');s=prior(w,drift,z)
        D,T=reading(s)
        bank=s[:5,1].copy()
        other=prior(prep(2048,'AC'[1-k])[0]+(prep(2048,'AC'[1-k]+'plus')[0]-prep(2048,'AC'[1-k]+'minus')[0])*x[j,1-k,0]/2e-5,0 if k else d0,x[j,1-k])
        bank[[0,2]]=other[[0,2],1]
        z1=chain(None,'AC',step=7e-5,nt=2,init=(w,s[-1,0],s[-1,1],bank,0.),noise=z[6:])
        ans.append([j,c,z[0],D-res[j,k,0],T-res[j,k,1],*list((z1[:,10]-res[j,k,7:9])*1e9)])
pd.DataFrame(ans,columns=['id','case','jitter1','diff_D','diff_T','diff_P7_ns','diff_P8_ns']).to_csv(p/'noise_check.csv',index=False)
print(np.max(abs(np.asarray(ans,dtype=object)[:,3:].astype(float)),axis=0))

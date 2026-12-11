"""Resolved long runs on the finite, originally lossless FCC board."""
from pathlib import Path
import gzip,subprocess,shutil
import numpy as np
import pandas as pd
from spectrum import path
rows=[];checks=[]
for m in (1.,1+.1576/.12,.25):
    for kick in (0.,.2):
        reference=None
        for k in (1050,1350):
            f=Path(f'data/lossless_long_m{m:.6f}_I{kick:.2f}_K{k}.csv')
            subprocess.run(['./pump',str(path(64,32,m,k)),str(f),'.01','1400','700','0','.01','1',str(kick)],check=True)
            d=pd.read_csv(f)
            if k==1350:
                with f.open('rb') as fi,gzip.GzipFile(str(f)+'.gz','wb',mtime=0) as fo:shutil.copyfileobj(fi,fo)
            f.unlink()
            v=d.vx.to_numpy()+1j*d.vy.to_numpy();t=d.time.to_numpy()
            err=max(abs(d.energy-d.energy.iat[0]-.01*t-d.impulse_work))
            assert err<2e-8
            if reference is None:reference=v
            for start,end in ((300,400),(550,680),(700.1,750),(850,950),(1100,1200),(1200,1390)):
                s=(t>=start)&(t<=end);phase=np.unwrap(np.angle(v[s]));om=np.diff(phase)/.1
                rows.append([m,k,kick,start,end,np.mean(om),np.std(om),np.median(abs(om)),np.min(abs(v[s])),np.sqrt(np.mean(abs(v[s])**2)),max(abs(v[s])),np.max(abs(v[s]-reference[s]))])
            checks.append([m,k,kick,err,max(abs(v-reference))])
pd.DataFrame(rows,columns=['mass','order','impulse','start','end','signed_mean_angular_velocity','sd_angular_velocity','median_abs_angular_velocity','min_speed','rms_speed','max_speed','max_abs_velocity_difference_orders']).to_csv('data/lossless_windows.csv',index=False)
pd.DataFrame(checks,columns=['mass','order','impulse','max_energy_error','max_abs_velocity_difference_orders']).to_csv('data/lossless_checks.csv',index=False)

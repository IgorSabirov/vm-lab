"""Short direct time test at the original elastic damping, gamma=0."""
from pathlib import Path
import subprocess, tempfile
import numpy as np
import pandas as pd
from spectrum import path
rows=[]
for m in (1.,1+.1576/.12,.25):
    vs=[]
    for k in (220,360):
        with tempfile.TemporaryDirectory() as tmp:
            f=Path(tmp)/'trial.csv'
            subprocess.run(['./pump',str(path(64,32,m,k)),str(f),'.01','50','40','0','.01','1','0'],check=True)
            d=pd.read_csv(f)
        v=d.vx.to_numpy()+1j*d.vy.to_numpy();vs.append(v)
        err=max(abs(d.energy-d.energy.iat[0]-.01*d.time))
        assert err<1e-9
        rows.append([m,k,d.energy.iat[0],d.energy.iat[-1],err,max(abs(vs[0]-v))])
pd.DataFrame(rows,columns=['mass','order','initial_E','final_E','max_energy_error','max_port_speed_change_vs_220']).to_csv('data/lossless.csv',index=False)

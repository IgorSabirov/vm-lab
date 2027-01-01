"""Single stochastic preparation from exact rest, no forcing during observation."""
import os,sys,csv,zipfile,tempfile
from pathlib import Path
import numpy as np
os.chdir(Path(__file__).resolve().parent)
with tempfile.TemporaryDirectory() as tmp:
    with zipfile.ZipFile('input/metronomes_moving_base.zip') as z:
        z.extractall(tmp)
    sys.path.insert(0,tmp)
    import experiment as e
    p=e.parameters(.5)
    with open('pulse.csv','w') as f:
        w=csv.writer(f);w.writerow(['step','sigma','id','branch','omega','omega1','omega2','lag','Rlag','mean_mag','min_mag','energy'])
        for h in [.05,.025]:
            for s in [.048,.012,.004,.0004]:
                from collections import Counter
                classes=Counter()
                for i in range(96):
                    y0=e.run(np.zeros(6),p,.25,s,812700+i,step=h)[-1]
                    out=e.run(y0,p,2400,step=h)
                    stats=e.stats(out[-1600:]);branch=e.branch(stats)
                    w.writerow([h,s,i,branch,*stats,e.energy(out[-1],p)])
                    classes[branch]+=1
                f.flush();print(h,s,classes,flush=True)

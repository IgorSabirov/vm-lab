from pathlib import Path
import numpy as np
import md,csv,sys
P=Path(__file__).resolve().parent
out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
with (out/'energy.csv').open('w') as f:
 w=csv.writer(f); w.writerow(['tag','mode','step','count','max_abs_dE_per_atom','last_temperature'])
 for p in sorted((P/'in').glob('*.npz')):
    z=np.load(p)
    if 'v' not in z:continue
    tag=p.stem; print(tag,flush=True)
    for mode,i in [('removed',len(z['x'])),('full',0)]:
        for dt in [.004,.002,.001]:
            X,V,th=md.run(z['y'][i:],z['v'][i:],dt=dt,blocks=20,alpha=0,save=1)
            assert np.all(th[:,1]==1) and len(X)==21
            w.writerow([tag,mode,dt,len(X[0]),max(abs(th[:,5]-th[0,4]))/len(X[0]),th[-1,2]])
            np.savez(out/f'{tag}_{mode}_{dt}.npz',X=X,V=V,th=th)

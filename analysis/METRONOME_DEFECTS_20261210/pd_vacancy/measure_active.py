"""Phase locking from ticks, with free phases. Near and bulk windows use identical Pd channels."""
import csv
import numpy as np
from model import DATA,make_lattice

def patch_phase(ph, xyz, center):
    pos=xyz[:,:2]-center
    ring=(np.max(abs(pos),axis=1)==1)&(xyz[:,2]!=0)
    assert sum(ring)==32
    p=ph[ring]
    drift=p[:,-1]-p[:,0]
    z=np.exp(2j*np.pi*p)
    coh=z@z.conj().T/z.shape[1]
    inds=np.triu_indices(len(z),k=1)
    return dict(mean_pair_plv=np.abs(coh[inds]).mean(),min_pair_plv=abs(coh[inds]).min(),
                relative_drift_turns=np.ptp(drift),freq_span=np.ptp(drift)/499.,
                min_freq=drift.min()/499.,max_freq=drift.max()/499.),coh

def analyze():
    rows=[]
    for path in sorted([*DATA.glob('active_*.npz'),*DATA.glob('long6400_*.npz')]):
        prefix,variant,seed,step=path.stem.split('_')
        duration=1600. if prefix=='active' else 6400.
        z=np.load(path)
        _,c,_=make_lattice(13,variant)
        xyz=np.tile(c,(2,1))
        ts=np.split(z['ticks'],np.cumsum(z['counts'])[:-1])
        grid=np.linspace(duration-510.,duration-11.,4001)
        assert grid[0]>=max(e[0] for e in ts) and grid[-1]<=min(e[-1] for e in ts)
        phase=np.array([np.interp(grid,e,np.arange(len(e))) for e in ts])
        for loc,cen in [('near',(0,0)),('far',(4,4))]:
            stats,_=patch_phase(phase,xyz,cen)
            rows.append(dict(duration=duration,variant=variant,seed=seed,step=step,region=loc,**stats))
    with (DATA/'active_summary.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    print('near')
    for r in rows:
        if r['region']=='near': print(*(r[k] for k in ('variant','seed','step','mean_pair_plv','min_pair_plv','relative_drift_turns','freq_span')))
if __name__=='__main__':analyze()

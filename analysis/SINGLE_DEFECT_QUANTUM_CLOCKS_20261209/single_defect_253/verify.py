"""Validate the time series, symmetry of the comparisons and the principal ratios."""
import csv,itertools,hashlib,json
from pathlib import Path
import numpy as np
from run import OUT
def main():
    total=0
    times=np.linspace(0,3,61)
    for p in OUT.glob('probe_*.csv'):
        a=np.genfromtxt(p,names=True,delimiter=',')
        assert len(a)==6*12*61,p
        assert all(np.isfinite(a[k]).all() for k in a.dtype.names),p
        for site,sign in itertools.product([0,1],[-1,0,1]):
            s=a[(a['site']==site)&(a['perturbation']==sign)]
            assert np.allclose(np.unique(s['lag']),times),p
            assert len(np.unique(s['s']))==12,p
            assert np.max(abs(s['s']))==1.6,p
        for site in [0,1]:
            ini=a[(a['site']==site)&(a['lag']==0)]
            assert np.allclose(ini['re'][:12],ini['re'][12:24],rtol=0,atol=1e-13)
            assert np.allclose(ini['im'][:12],ini['im'][24:],rtol=0,atol=1e-13)
        total+=1
    f=list(csv.DictReader((OUT/'refined.csv').open()))
    for d in [.39,.43]:
        ss=[x for x in f if float(x['depth'])==d and float(x['dx'])==.0025]
        assert len(ss)==4
        assert all(float(r['phase_both_ratio'])>1 for r in ss if r['event']=='initial')
        assert all(float(r['phase_both_ratio'])<1 for r in ss if r['event'] in ('up1','up2'))
    t=np.genfromtxt(OUT/'scan_d0.47_x0.005_s0.csv',names=True,delimiter=',')
    assert max(t['mean_density'])<.98 and t['t'][-1]==24
    assert total==sum(len(list(csv.DictReader((OUT/fn).open()))) for fn in ('refined.csv','other_densities.csv','summary.csv'))
    print("verified",total,"paired pulse experiments;",total*6*61*12,"detector samples")
if __name__=='__main__': main()

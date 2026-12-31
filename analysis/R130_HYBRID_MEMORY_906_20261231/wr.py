"""Concordance for paired kinetic contacts. Counts compare the two trajectories row by row."""
from pathlib import Path
import csv,gzip
from collections import Counter
import numpy as np
root=Path(__file__).resolve().parent
def read(s,f):
    with gzip.open(root/'build'/f'wr_{s:+d}_{f}.csv.gz','rt') as file:
        reader=csv.reader(file);head=next(reader)
        dat=np.array(list(reader),dtype=int)
    assert dat.shape==(9972,len(head))
    assert np.array_equal(dat[:,0],np.arange(1,9973)) and np.all(dat[:,1]==s) and np.all(dat[:,2]==f)
    assert np.all((0<=dat[:,3:])&(dat[:,3:]<=24))
    tab=dict(zip(head,dat.T))
    assert not tab['off_exchange'].any()
    assert not tab['off_E'].any()
    assert np.all(tab['off_I']>0)
    # Identical interventions can act on different colours.
    for i in np.flatnonzero((tab['on_E']>0)&(tab['on_exchange']==0)):
        assert 0<tab['alt_first_exchange'][i]==tab['base_first_exchange'][i]<=tab['on_E'][i]
    return tab
totals=[];grids=[];groups=[]
for sign in [-1,1]:
    a,b=[read(sign,f) for f in (1024,2048)]
    for key in ('off_E','off_N','off_I','off_W','off_exchange'):
        assert np.array_equal(a[key],b[key])
    for key in list(a)[3:]:
        u,v=a[key],b[key]
        grids.append([sign,key,sum((u>0)&(v>0)),sum((u>0)&(v==0)),sum((u==0)&(v>0)),sum((u==0)&(v==0)),sum(u!=v)])
    for rate,t in [(1024,a),(2048,b)]:
        for i in [0,1,2]:
            m=(t['off_W']>0)==i if i<2 else np.ones(9972,dtype=bool)
            keys=['off_E','off_N','off_I','on_E','on_N','on_I','on_W','on_exchange']
            totals.append([sign,rate,('equal','changed','all')[i],sum(m),*[np.count_nonzero(t[k][m]) for k in keys],
                np.count_nonzero(m&(t['on_I']>0)&(t['on_E']==0)),
                np.count_nonzero(m&(t['on_E']>0)&(t['on_exchange']==0))])
    with open(root/'build'/'projection.csv') as f:
        nominal=np.array([bool(z['first_W']) for z in csv.DictReader(f)])
    for name,m in [('full_W_equal',~nominal),('full_W_diff',nominal)]:
        groups.append([sign,name,sum(m),sum(m&(a['off_W']>0)),sum(m&(a['on_E']>0)),sum(m&(b['on_E']>0)),sum(m&(a['on_E']>0)&(b['on_E']>0)),sum(m&(a['on_E']==0)&(b['on_E']==0)&(a['on_I']>0)&(b['on_I']>0))])
for name,head,rows in [
    ('wr_summary','s rate off_W_24 cases off_E off_N off_I on_E on_N on_I on_W on_exchange on_I_without_E on_E_same_exchange',totals),
    ('wr_grids','s observable both coarse_only fine_only neither first_time_disagrees',grids),
    ('wr_groups','s original_W cases off_W_24 on_E_1024 on_E_2048 on_E_both on_I_without_E_both',groups)]:
    with open(root/'results'/(name+'.csv'),'w') as f:
        wr=csv.writer(f,lineterminator='\n');wr.writerow(head.split());wr.writerows(rows)

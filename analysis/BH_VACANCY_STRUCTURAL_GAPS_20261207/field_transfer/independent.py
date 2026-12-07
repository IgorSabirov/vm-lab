"""Cross-check the long-run catalogue against its archived histories and final field profiles."""
from pathlib import Path
import numpy as np
import json
import sys
from analyze import data
root=Path(sys.argv[1])
rows=json.loads((root/'catalog.json').read_text())
for r in rows:
    a=data(root,r['tag'])
    q=np.load(root/(r['tag']+'.npz'))
    y=np.asarray(q['fields'][-1,2],dtype=float);x=q['x'];t=r['end']
    assert np.isclose(q['t'][-1],t) and np.isclose(a['t'][-1],t)
    crossings=np.where((y[:-1]>=np.pi)!=(y[1:]>=np.pi))[0]
    assert len(crossings)==2
    roots=[x[i]+(np.pi-y[i])*(x[i+1]-x[i])/(y[i+1]-y[i]) for i in crossings]
    assert abs(roots[-1]-r['wall_end'])<1e-5
    v=np.polyfit(a['t'][a['t']>=t-24],a['wall'][a['t']>=t-24],1)[0]
    assert abs(v-r['v'])<1e-10
    dist=5*np.sqrt(1-v*v)/r['mu']
    for pos,charge in zip(roots,r['local_Q']):
        lo,hi=np.interp([pos-dist,pos+dist],x,y)
        assert abs((hi-lo)/(2*np.pi)-charge)<1e-5
    assert a['EB'][-1]==r['E_B']
print('Verified',len(rows),'sets of two final walls, their positions, charges, velocities and field energies.')
